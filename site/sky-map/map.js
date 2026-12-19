'use strict';
const $ = selector => document.querySelector(selector);
const view = $('#viewport');
const layer = $('#markers');
const editor = $('#editor');
const key = 'aeterna.campaign1.marks.v1';
const BADGES = {'WFI09-2986': ' · Tier 2 Verified Discovery'};
let fields, field, selected, draft, atlas;
let pins = [];
let width = 0, height = 0, minZoom = 1, maxZoom = 1;
let marking = false;
let transform = d3.zoomIdentity;

function element(tag, text, className) {
  const node = document.createElement(tag);
  if (className) node.className = className;
  if (text !== undefined) node.textContent = text;
  return node;
}

// Coordinates use image edges with +y down, including the half-pixel offset.
function position({field, x, y, ra, dec}) {
  if (field==='LMC') return [ra,dec];
  const {grid, width, height} = fields[field];
  const n = grid[0].length - 1;
  const u = x * n / width, v = y * n / height;
  const i = Math.min(n - 1, Math.floor(u)), j = Math.min(n - 1, Math.floor(v));
  return grid.map(rows => {
    const at = row => row[i] + (row[i+1] - row[i]) * (u-i);
    return at(rows[j]) + (at(rows[j+1]) - at(rows[j])) * (v-j);
  });
}

function format([ra, dec]) {
  return 'RA ' + ra.toFixed(5) + '°  Dec ' + dec.toFixed(5) + '°';
}

function valid(p) {
  if (p?.field==='LMC') return Number.isFinite(p.ra) && Number.isFinite(p.dec) &&
    p.ra>=0 && p.ra<360 && Math.abs(p.dec)<=90;
  const f = fields[p?.field];
  return f && Number.isFinite(p.x) && Number.isFinite(p.y) &&
    p.x >= 0 && p.y >= 0 && p.x < f.width && p.y < f.height;
}

function point(screen) {
  if (atlas) return atlas.locate(...screen);
  const [x,y] = transform.invert(screen);
  const p = {field,x,y};
  return valid(p) ? p : null;
}

function readout(screen) {
  const p = point(screen);
  $('#coords').textContent = p ? format(position(p)) : 'Outside image';
}

function render() {
  if (atlas) return atlas.update();
  const {k,x,y} = transform;
  $('#sky').style.transform = 'translate('+x+'px,'+y+'px) scale('+k+')';
  for (const button of layer.children) {
    const p = button.source;
    const [sx,sy] = transform.apply([p.x,p.y]);
    button.hidden = sx < 0 || sx > width || sy < 0 || sy > height;
    button.style.left = sx+'px';
    button.style.top = sy+'px';
    button.classList.toggle('left', sx > width / 2);
  }
  $('#magnification').textContent = (k/minZoom).toFixed(1)+'×';
  $('#minus').disabled = k <= minZoom + 1e-7;
  $('#plus').disabled = k >= maxZoom - 1e-7;
  const perArcsec = fields[field].compass.N_px_per_arcsec * k;
  const arcsec = [120,60,30,15,10,5,2,1,.5,.2,.1,.05].find(a => a*perArcsec <= 88);
  $('#scale').style.width = arcsec * perArcsec + 'px';
  $('#scale').textContent = arcsec + '″';
  readout([view.clientWidth/2,view.clientHeight/2]);
}

const zoom = d3.zoom().filter(e => e.type === 'wheel' ||
  (!e.button && !e.target.closest('button'))).clickDistance(4)
  .on('zoom', event => {
    transform = event.transform;
    render();
  });
const surface = d3.select(view).call(zoom);

function centerAt(x, y, k) {
  const next = d3.zoomIdentity.translate(width/2-x*k, height/2-y*k).scale(k);
  surface.call(zoom.transform, zoom.constrain()(next, [[0,0],[width,height]], zoom.translateExtent()));
}

function resize(reset = false) {
  if (atlas) return atlas.update();
  if (!field) return;
  const w = view.clientWidth, h = view.clientHeight;
  if (!w || !h || (!reset && w === width && h === height)) return;
  const previous = width && height ? transform.invert([width/2,height/2]) : null;
  const ratio = transform.k / minZoom;
  width = w;
  height = h;
  const f = fields[field];
  minZoom = Math.min(width/f.width, height/f.height);
  maxZoom = field === 'WFI09' ? 10 : 28;
  zoom.scaleExtent([minZoom,maxZoom]).translateExtent([[0,0],[f.width,f.height]]);
  if (reset || !previous || !Number.isFinite(ratio)) {
    // Frame the WFI09 candidates, leaving room for labels above and below.
    const k = field === 'WFI09' ? Math.min(height/3600, Math.max(width/f.width,height/3800))
      : Math.max(minZoom, Math.min(Math.max(width,height)/f.width, minZoom*1.6));
    centerAt(field === 'WFI09' ? 1800 : f.width/2, f.height/2, k);
  } else {
    centerAt(...previous, Math.max(minZoom, Math.min(maxZoom, ratio*minZoom)));
  }
}

function compass(axes) {
  const svg = d3.select('#compass');
  svg.selectAll('*').remove();
  for (const direction of ['N','E']) {
    const [x,y] = axes[direction];
    svg.append('line').attr('x2', 21*x).attr('y2', -21*y);
    svg.append('text').attr('x',30*x).attr('y',-30*y+4).attr('text-anchor','middle').text(direction);
  }
}

function changeField(name) {
  setMarking(false);
  selected = null;
  if (atlas) {
    atlas.focus(name);
    populate();
    return;
  }
  if (name==='LMC') return;
  field = name;
  $('#source').textContent = 'Roman · '+name+' / F146';
  const f = fields[field];
  for (const button of document.querySelectorAll('[data-field]')) {
    button.setAttribute('aria-pressed', button.dataset.field === name);
  }
  $('#product').textContent = 'Current exposure · '+ f.product;
  $('#sky').alt = 'Roman F146 observation of the Large Magellanic Cloud on '+field;
  $('#sky').src = field+'.webp';
  $('#sky').style.imageRendering = field === 'WFI01' ? 'pixelated' : 'auto';
  compass(f.compass);
  resize(true);
  populate();
}

function select(p) {
  if (!atlas && p.field !== field && p.field!=='LMC') changeField(p.field);
  setMarking(false);
  selected = p;
  populate();
  if (atlas) atlas.focus(p.field,p);
  else if (p.field!=='LMC') centerAt(p.x,p.y,Math.min(maxZoom, Math.max(transform.k, field==='WFI09' ? 1.5 : 6)));
  if ((atlas || p.field!=='LMC') && view.getBoundingClientRect().top < 0) view.scrollIntoView({block:'center'});
}

function populate() {
  layer.replaceChildren();
  $('#candidates').replaceChildren();
  $('#pins').replaceChildren();
  $('#export').hidden = !pins.length;
  $('#selection').hidden = true;
  const sources = [...fields.WFI09.objects, ...fields.WFI01.objects, ...pins];
  for (const p of sources) {
    const pin = !p.id;
    const name = pin ? p.name : p.id;
    const active = selected === p;
    const row = element('div', undefined, 'entry'+(active?' active':''));
    const locate = element('button', undefined, 'locate');
    locate.append(element('span','','dot'), document.createTextNode(name + (BADGES[p.id] || '')));
    locate.setAttribute('aria-expanded', active);
    locate.onclick = event => {
      if (active) { selected = null; populate(); }
      else select(p);
      if (event.detail===0) {
        const list = pin ? pins : sources;
        document.querySelectorAll(pin ? '#pins .locate' : '#candidates .locate')[list.indexOf(p)].focus();
      }
    };
    row.append(locate);
    if (active) {
      const info = element('div',undefined,'info');
      info.append(element('p',p.field==='LMC' ? 'Sky position' : p.field+' · F146'), element('p',format(p.sky || position(p))));
      if (pin) {
        const remove = element('button','Remove mark');
        remove.onclick = () => { pins = pins.filter(item => item !== p); selected = null; savePins(); };
        info.append(remove);
      } else {
        const link = element('a','Read article →');
        link.href = '../discoveries/'+p.id.toLowerCase()+'/';
        const save = element('button','Save marker');
        save.onclick = () => beginMark({field:p.field,x:p.x,y:p.y}, p.id);
        info.append(link,save);
        $('#selection').href = link.href;
        $('#selection').textContent = name + ' · Read article →';
        $('#selection').hidden = false;
      }
      row.append(info);
    }
    $(pin?'#pins':'#candidates').append(row);
    if (!atlas && p.field !== field) continue;
    // Keep the article clickable under an exact bookmark. It remains in My marks.
    if (pin && fields[p.field]?.objects.some(o=>o.x===p.x && o.y===p.y)) continue;
    const marker = element('button', undefined, 'marker'+(pin?' pin':'')+(active?' active':''));
    marker.source = p;
    marker.title = name + (BADGES[p.id] || '');
    marker.tabIndex = -1; // The object list is the keyboard equivalent.
    marker.append(element('span', name + (BADGES[p.id] || '')));
    marker.setAttribute('aria-label','Locate '+name);
    marker.onclick = event => { event.stopPropagation(); select(p); };
    layer.append(marker);
  }
  render();
}

function savePins() {
  try { localStorage.setItem(key, JSON.stringify(pins)); }
  catch { $('#storage').textContent = 'Browser storage unavailable. Export your marks before leaving.'; }
  populate();
}

function setMarking(value) {
  marking = value;
  view.classList.toggle('marking', value);
  $('#mark').setAttribute('aria-pressed',value);
  $('#mark span').textContent = value ? 'Cancel' : 'Mark position';
  $('#hint').hidden = !value;
  $('#hint').textContent = 'Select a point on the image.';
}

function beginMark(p, label) {
  if (!p) { $('#hint').textContent = 'Choose a point inside the image.'; return; }
  draft = p;
  setMarking(false);
  $('#pin-coords').textContent = (p.field==='LMC' ? 'Sky position' : p.field)+' · '+format(position(p));
  $('#name').value = label || 'Mark '+(pins.length+1);
  editor.showModal();
  $('#name').select();
}

$('#mark').onclick = () => setMarking(!marking);
view.onclick = event => {
  if (marking && !event.defaultPrevented) beginMark(point(d3.pointer(event,view)));
};
$('#cancel').onclick = () => editor.close();
editor.querySelector('form').onsubmit = event => {
  event.preventDefault();
  draft.name = $('#name').value.trim();
  pins.unshift(draft);
  selected = draft;
  editor.close();
  savePins();
  $('#pins').scrollTop = 0;
};
$('#export').onclick = () => {
  const rows = ['label,detector,ra_deg_icrs,dec_deg_icrs,exposure'];
  for (const p of pins) {
    // Quote spreadsheet formula prefixes as text in the exported label.
    const label = p.name.replace(/^[=+@-]/, "'$&").replaceAll('"','""');
    rows.push(['"'+label+'"',p.field==='LMC'?'':p.field,...position(p).map(x=>x.toFixed(7)),fields[p.field]?.product || ''].join(','));
  }
  const link = element('a');
  link.href = URL.createObjectURL(new Blob([rows.join('\r\n')+'\r\n'], {type:'text/csv'}));
  link.download = 'aeterna-lmc-marks.csv';
  link.click();
  setTimeout(()=>URL.revokeObjectURL(link.href),1000);
};
$('#labels').onclick = () => {
  const quiet = layer.classList.toggle('quiet');
  $('#groups').classList.toggle('quiet',quiet);
  $('#labels').setAttribute('aria-pressed',!quiet);
};
function zoomBy(factor) {
  if (atlas) atlas.zoomBy(factor);
  else surface.call(zoom.scaleBy,factor);
}
$('#plus').onclick = () => zoomBy(1.6);
$('#minus').onclick = () => zoomBy(1/1.6);
$('#reset').onclick = () => changeField(atlas ? 'LMC' : field);
for (const button of document.querySelectorAll('[data-field]')) {
  button.onclick = () => changeField(button.dataset.field);
}
view.addEventListener('pointermove', e => {
  if (e.pointerType==='mouse' && !e.buttons) readout(d3.pointer(e,view));
});
view.addEventListener('pointerleave', () => readout([view.clientWidth/2,view.clientHeight/2]));
view.onkeydown = event => {
  if (event.altKey || event.ctrlKey || event.metaKey) return;
  const steps = {ArrowLeft:[64,0], ArrowRight:[-64,0], ArrowUp:[0,64], ArrowDown:[0,-64]};
  const k = event.key;
  if (steps[k] && atlas) atlas.pan(...steps[k]);
  else if (steps[k]) surface.call(zoom.translateBy, ...steps[k].map(d => d/transform.k));
  else if (k==='+' || k==='=') $('#plus').click();
  else if (k==='-') $('#minus').click();
  else if (k==='Home') $('#reset').click();
  else if (k.toLowerCase()==='m') beginMark(point([view.clientWidth/2,view.clientHeight/2]));
  else return;
  event.preventDefault();
};
document.addEventListener('keydown', e => { if (e.key==='Escape' && marking) setMarking(false); });

function useDetectorView() {
  atlas = null;
  view.classList.remove('overview');
  surface.call(zoom);
  $('[data-field=LMC]').disabled = true;
  $('#notice').hidden = false;
  $('#notice').textContent = 'Sky overview unavailable. Showing the original Roman detector views.';
  changeField('WFI09');
}

async function start() {
  const response = await fetch('fields.json');
  if (!response.ok) throw Error('Unable to load field coordinates');
  fields = await response.json();
  for (const [key,f] of Object.entries(fields)) {
    for (const p of f.objects) p.field = key;
  }
  try {
    pins = JSON.parse(localStorage.getItem(key) || '[]').filter(p =>
      valid(p) && !p.id && typeof p.name==='string' && p.name.trim().length>0);
  } catch { $('#storage').textContent = 'Browser storage unavailable. Export your marks before leaving.'; }
  $('#loading').hidden = true;
  $('.workspace').hidden = false;
  $('.workspace').inert = true;
  new ResizeObserver(()=>resize()).observe(view);
  try {
    atlas = await createAtlas();
    surface.on('.zoom', null);
    view.classList.add('overview');
    $('[data-field=LMC]').disabled = false;
    $('#notice').hidden = true;
    changeField('LMC');
  } catch (error) {
    console.warn(error);
    useDetectorView();
  } finally {
    $('.workspace').inert = false;
  }
}

function failed() {
  $('.workspace').hidden = true;
  $('#loading').hidden = false;
  $('#loading').textContent = 'Map unavailable. ';
  const fallback = element('a','Open the static sky map');
  fallback.href = '../images/lmc-five-sources.png';
  $('#loading').append(fallback);
}
$('#sky').onerror = failed;
start().catch(error=>{ console.error(error); failed(); });
