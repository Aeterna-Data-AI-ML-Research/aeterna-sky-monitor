'use strict';

// Aladin supplies the sky projection and color tiles. Draw each Roman exposure
// as a textured mesh using the same measured WCS grid as the pixel readout.
function romanLayer(canvas) {
  const gl = canvas.getContext('webgl2', {alpha:true, antialias:true});
  if (!gl) throw Error('WebGL 2 unavailable');
  const program = gl.createProgram();
  function shader(type, source) {
    const s = gl.createShader(type);
    gl.shaderSource(s, source);
    gl.compileShader(s);
    if (!gl.getShaderParameter(s,gl.COMPILE_STATUS)) throw Error(gl.getShaderInfoLog(s));
    gl.attachShader(program,s);
  }
  shader(gl.VERTEX_SHADER, `#version 300 es
    in vec4 vertex;
    out vec2 uv;
    void main() {
      gl_Position = vec4(vertex.xy, 0., 1.);
      uv = vertex.zw;
    }`);
  shader(gl.FRAGMENT_SHADER, `#version 300 es
    precision highp float;
    uniform sampler2D image;
    in vec2 uv;
    out vec4 color;
    void main() { color = texture(image, uv); }`);
  gl.linkProgram(program);
  if (!gl.getProgramParameter(program,gl.LINK_STATUS)) throw Error(gl.getProgramInfoLog(program));
  gl.useProgram(program);
  gl.bindBuffer(gl.ARRAY_BUFFER, gl.createBuffer());
  gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER, gl.createBuffer());
  const loc = gl.getAttribLocation(program,'vertex');
  gl.enableVertexAttribArray(loc);
  gl.vertexAttribPointer(loc,4,gl.FLOAT,false,0,0);
  const textures = new Map();
  function load(name, refresh, fail) {
    const image = new Image();
    textures.set(name,null);
    image.onload = () => {
      const texture = gl.createTexture();
      gl.bindTexture(gl.TEXTURE_2D,texture);
      gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_WRAP_S,gl.CLAMP_TO_EDGE);
      gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_WRAP_T,gl.CLAMP_TO_EDGE);
      gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MAG_FILTER,gl.NEAREST);
      gl.texImage2D(gl.TEXTURE_2D,0,gl.RGBA,gl.RGBA,gl.UNSIGNED_BYTE,image);
      gl.generateMipmap(gl.TEXTURE_2D);
      if (gl.getError() !== gl.NO_ERROR) return fail();
      textures.set(name,texture);
      refresh();
    };
    image.onerror = fail;
    image.src = name+'.webp';
  }
  function clear(w,h) {
    const ratio = Math.min(devicePixelRatio,2);
    if (canvas.width!==Math.round(w*ratio) || canvas.height!==Math.round(h*ratio)) {
      canvas.width = Math.round(w*ratio);
      canvas.height = Math.round(h*ratio);
      gl.viewport(0,0,canvas.width,canvas.height);
    }
    gl.clear(gl.COLOR_BUFFER_BIT);
  }
  function draw(name, grid, project, w, h, refresh, fail) {
    if (!textures.has(name)) load(name,refresh,fail);
    const texture = textures.get(name);
    if (!texture) return false;
    const n = grid[0].length-1;
    const vertices = new Float32Array((n+1)**2*4);
    const indices = new Uint16Array(n*n*6);
    let index = 0;
    for (let j=0; j<=n; j++) {
      for (let i=0; i<=n; i++) {
        const [x,y] = project(grid[0][j][i],grid[1][j][i]);
        const v = j*(n+1)+i;
        vertices.set([2*x/w-1, 1-2*y/h, i/n, j/n],v*4);
        if (i<n && j<n) {
          indices.set([v,v+1,v+n+1, v+n+1,v+1,v+n+2],index);
          index+=6;
        }
      }
    }
    gl.bindTexture(gl.TEXTURE_2D,texture);
    gl.bufferData(gl.ARRAY_BUFFER,vertices,gl.DYNAMIC_DRAW);
    gl.bufferData(gl.ELEMENT_ARRAY_BUFFER,indices,gl.STATIC_DRAW);
    gl.drawElements(gl.TRIANGLES,indices.length,gl.UNSIGNED_SHORT,0);
    return true;
  }
  return {clear,draw};
}

async function createAtlas() {
  const ready = new Promise((resolve,reject)=>{
    const script = document.createElement('script');
    script.src = 'https://aladin.cds.unistra.fr/AladinLite/api/v3/3.9.5/aladin.js';
    script.onload = () => resolve(A.init);
    script.onerror = () => reject(Error('Aladin Lite unavailable'));
    document.head.append(script);
  });
  await Promise.race([ready, new Promise((_,reject) =>
    setTimeout(()=>reject(Error('Aladin Lite loading timed out')),15000))]);
  const images = romanLayer($('#exposures'));
  const lmc = [80.89,-69.2];
  const homeWidth = () => 10.5 * Math.max(1,view.clientWidth/view.clientHeight);
  const sky = A.aladin('#atlas', {
    target:lmc.join(' '), fov:homeWidth(), cooFrame:'ICRS',
    survey:'https://irsa.ipac.caltech.edu/data/hips/Spitzer/SAGE-LMC',
    backgroundColor:'rgb(3,7,13)',
    showReticle:false, showZoomControl:false, showFullscreenControl:false,
    showLayersControl:false, showProjectionControl:false, showFrame:false,
    showCooLocation:false, showFov:false, showStatusBar:false, log:false
  });
  sky.setFoVRange(.0006,22);
  const project = (ra,dec) => sky.world2pix(ra,dec) || [Infinity,Infinity];
  const corners = {};
  const footprints = {};
  const buttons = {};
  const visible = new Set();
  for (const [name,f] of Object.entries(fields)) {
    corners[name] = [[0,0],[f.width,0],[f.width,f.height],[0,f.height]]
      .map(([x,y])=>position({field:name,x,y}));
    footprints[name] = d3.select('#footprints').append('polygon');
    const b = element('button',undefined,'cluster '+name);
    b.center = {field:name,x:f.width/2,y:f.height/2};
    b.append(element('span',name+' · '+f.objects.length));
    b.setAttribute('aria-label','Zoom to '+name);
    b.onclick = () => changeField(name);
    $('#groups').append(b);
    buttons[name] = b;
  }

  function go(center,fov) {
    sky.gotoRaDec(...center);
    sky.setFoV(fov);
    update();
  }
  function focus(name,p) {
    if (name==='LMC') return go(p ? position(p) : lmc,p ? .4 : homeWidth());
    const f = fields[name];
    const center = p || {field:name,x:f.width/2,y:f.height/2};
    const span = f.width / f.compass.N_px_per_arcsec / 3600;
    const aspect = Math.max(1,view.clientWidth/view.clientHeight);
    go(position(center), (p ? Math.min(.009,span*.65) : span*1.38)*aspect);
  }
  function locate(x,y) {
    const [ra,dec] = sky.pix2world(x,y);
    // Solve the measured pixel-to-sky transform locally. Only associate a
    // mark with an exposure if that image was actually drawn under the mark.
    for (const name of visible) {
      const f = fields[name];
      const p = {field:name,x:f.width/2,y:f.height/2};
      for (let i=0;i<6;i++) {
        const [a,b] = position(p);
        if (Math.hypot(ra-a,dec-b)<1e-9) return p;
        const dx = p.x<1 ? 1 : -1, dy = p.y<1 ? 1 : -1;
        const [ax,bx] = position({...p,x:p.x+dx});
        const [ay,by] = position({...p,y:p.y+dy});
        const det = (ax-a)*(by-b)-(ay-a)*(bx-b);
        p.x += dx*((ra-a)*(by-b)-(dec-b)*(ay-a))/det;
        p.y += dy*((dec-b)*(ax-a)-(ra-a)*(bx-b))/det;
        if (p.x < -4 || p.x > f.width+4 || p.y < -4 || p.y > f.height+4) break;
        p.x = Math.max(0,Math.min(f.width-1e-8,p.x));
        p.y = Math.max(0,Math.min(f.height-1e-8,p.y));
      }
    }
    return {field:'LMC',ra,dec};
  }
  function update() {
    if (!atlas) return;
    const w = view.clientWidth, h = view.clientHeight;
    if (!w || !h) return;
    const fov = sky.getFoV()[0];
    const scale = w/fov/3600;
    images.clear(w,h);
    visible.clear();
    let loading = false;
    for (const [name,f] of Object.entries(fields)) {
      const poly = corners[name].map(c=>project(...c));
      const [cx,cy] = project(...position({field:name,x:f.width/2,y:f.height/2}));
      const size = f.width*scale/f.compass.N_px_per_arcsec;
      const onScreen = Math.abs(cx-w/2)<=w/2+size*.72 && Math.abs(cy-h/2)<=h/2+size*.72;
      const draw = onScreen && size>=50;
      if (draw) {
        if (images.draw(name,f.grid,project,w,h,update,useDetectorView)) visible.add(name);
        else loading = true;
      }
      footprints[name].attr('points',onScreen ? poly.map(p=>p.join(',')).join(' ') : null);
      const b = buttons[name];
      b.hidden = !onScreen || size>=Math.min(240,w*.64);
      b.style.left = cx+'px';
      b.style.top = cy+'px';
    }
    for (const button of layer.children) {
      const p = button.source;
      const [sx,sy] = project(...position(p));
      button.hidden = (p.id && !buttons[p.field].hidden) || sx<0 || sx>w || sy<0 || sy>h;
      if (button.hidden) continue;
      button.style.left = sx+'px';
      button.style.top = sy+'px';
      // The closest pair need opposite label directions on narrow views.
      const side = {'WFI09-212287':true,'WFI09-180283':false,'WFI09-2986':true}[p.id];
      button.classList.toggle('left',sx<125 ? false : sx>w-125 ? true : side ?? sx>w/2);
    }
    const name = [...visible][0];
    view.classList.toggle('infrared',!!name);
    $('#source').textContent = loading ? 'Loading Roman image…' :
      name ? 'Roman · '+name+' / F146' : 'Spitzer · SAGE-LMC';
    $('#product').textContent = name ? 'Roman exposure · '+fields[name].product : '';
    for (const b of document.querySelectorAll('[data-field]')) {
      b.setAttribute('aria-pressed', b.dataset.field===(name || 'LMC'));
    }
    $('#magnification').textContent = fov>=1 ? fov.toFixed(1)+'°' :
      fov>=1/60 ? (fov*60).toFixed(1)+'′' : (fov*3600).toFixed(1)+'″';
    $('#plus').disabled = fov<=.000601;
    $('#minus').disabled = fov>=21.99;
    const arcsec = [21600,14400,7200,3600,1800,900,600,300,120,60,30,15,10,5,2,1,.5,.2,.1,.05].find(a=>a*scale<=80) || .01;
    $('#scale').style.width = arcsec*scale+'px';
    $('#scale').textContent = arcsec>=3600 ? arcsec/3600+'°' : arcsec>=60 ? arcsec/60+'′' : arcsec+'″';
    $('#coords').textContent = format(sky.getRaDec());
  }
  // Marker buttons sit above the atlas, so wheel events on them would scroll
  // the page instead of moving into the indicated field.
  view.addEventListener('wheel', event=>{
    const button = event.target.closest('.cluster,.marker');
    if (!atlas || !button || !event.deltaY) return;
    event.preventDefault();
    const target = button.source || button.center;
    go(position(target),sky.getFoV()[0]*(event.deltaY<0 ? .75 : 1.33));
  },{passive:false});
  for (const canvas of view.querySelectorAll('canvas')) {
    canvas.addEventListener('webglcontextlost',useDetectorView,{once:true});
  }
  // Aladin initially sizes its canvas to the window, then to the map.
  // Refit after that first layout unless the reader has already moved.
  let initial = true;
  function interacted() { initial = false; }
  for (const event of ['pointerdown','wheel','keydown']) {
    $('.workspace').addEventListener(event,interacted,{once:true,passive:true});
  }
  sky.on('resizeChanged',()=>{
    if (initial) focus('LMC');
    else update();
  });
  for (const event of ['positionChanged','zoomChanged']) sky.on(event,update);
  return {focus,locate,update,zoomBy:factor=>sky.setFoV(sky.getFoV()[0]/factor),
    pan:(dx,dy)=>sky.gotoRaDec(...sky.pix2world(view.clientWidth/2-dx,view.clientHeight/2-dy))};
}
