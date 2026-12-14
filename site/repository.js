// Only external GitHub links depend on the Pages project name. Internal URLs stay relative.
(() => {
  const project = new URL('../', document.currentScript.src).pathname.split('/').filter(Boolean).pop();
  if (!project) return;
  for (const link of document.querySelectorAll('a[data-github]')) {
    const path = link.dataset.github;
    link.href += '/' + project + (path ? '/blob/main/' + path : '');
  }
})();
