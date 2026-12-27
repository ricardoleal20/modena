const repo = "https://github.com/ricardoleal20/modena";
const icons = {
  book: '<path d="M12 6c-3-2-6-2-10-1v14c4-1 7-1 10 1 3-2 6-2 10-1V5c-4-1-7-1-10 1zm0 0v14"/>',
  github: '<path fill="currentColor" stroke="none" d="M12 .9a11.4 11.4 0 00-3.6 22.2c.57.11.78-.24.78-.54v-2.12c-3.17.69-3.84-1.34-3.84-1.34-.51-1.32-1.26-1.67-1.26-1.67-1.04-.71.08-.7.08-.7 1.14.09 1.75 1.17 1.75 1.17 1.01 1.75 2.68 1.25 3.32.96.1-.74.39-1.25.72-1.54-2.53-.29-5.19-1.26-5.19-5.63 0-1.24.44-2.26 1.17-3.06-.12-.29-.5-1.45.11-3.02 0 0 .96-.31 3.14 1.17a10.9 10.9 0 015.72 0c2.18-1.48 3.14-1.17 3.14-1.17.62 1.57.23 2.73.11 3.02.73.8 1.17 1.82 1.17 3.06 0 4.38-2.67 5.34-5.21 5.62.41.35.78 1.05.78 2.11v3.14c0 .3.21.66.79.54A11.4 11.4 0 0012 .9z"/>',
  copy:'<rect x="8" y="8" width="12" height="13" rx="2"/><path d="M15 5V4a1 1 0 00-1-1H4a1 1 0 00-1 1v10a1 1 0 001 1h1"/>',
  check:'<path d="M4 12l5 5L20 6"/>',
  cube:'<path d="M12 2L3 7v10l9 5 9-5V7L12 2zm0 20V12L3 7m9 5l9-5"/>',
  terminal:'<path d="M4 6l6 6-6 6m8 0h8"/>',
  play:'<path fill="currentColor" stroke="none" d="M6 4q0-2 2-1l13 8q1 1 0 2L8 21q-2 1-2-1z"/>',
  pause:'<path d="M8 5v14m8-14v14" stroke-width="4" stroke-linecap="round"/>',
  reset:'<path d="M3 5v5h5M3 10a9 9 0 117 11"/>',
  plot:'<path d="M2 17c5 0 4-12 7-12s2 13 5 13 2-7 5-7 1 3 4 3"/>',
  expand:'<path d="M9 4H4v5m11-5h5v5M4 15v5h5m11-5v5h-5"/>',
  download:'<path d="M12 3v12m-5-5 5 5 5-5M4 16v4h16v-4"/>',
  menu:'<path d="M3 7h18M3 16h18"/>',
  close:'<path d="M5 5L19 19M5 19L19 5"/>',
  plus:'<path d="M4 12h16M12 4v16"/>',
  drag:'<path d="M5 9C0 12 4 16 12 16s12-4 7-7m-9 4 3 3-3 3"/><ellipse cx="12" cy="11" rx="4.5" ry="8.5" transform="rotate(-35 12 11)"/>'
};
function icon(key){return '<svg viewBox="0 0 24 24" width="20" height="20" fill="none" stroke="currentColor" stroke-linecap="round" stroke-linejoin="round" stroke-width="1.75" aria-hidden="true">'+icons[key]+'</svg>'}
const here = document.body.dataset.page;
// Resolve links from the shared script so nested guides also work under a project path.
const siteRoot = new URL(".", document.currentScript.src).href;
const brand = `<a href="${siteRoot}" class="brand"><img alt="" src="${siteRoot}logo.png" width="38" height="38">MODENA</a>`;
const header=document.getElementById("header");
header.innerHTML=`<div class="wrap mast">${brand}<nav id="navigation" aria-label="Primary"><a href="${siteRoot}" ${here==='home'?'aria-current="page"':''}>Overview</a><a href="${siteRoot}workbench.html" ${here==='viewer'?'aria-current="page"':''}>Workbench<span class="new">New</span></a><a href="${siteRoot}#capabilities">Engine</a><a href="${siteRoot}quick-start/" ${here==='docs'?'aria-current="page"':''}>Documentation</a></nav><a class="github" href="${repo}" aria-label="MODENA on GitHub">${icon("github")}<span>GitHub</span></a><button id="menu" aria-controls="navigation" aria-expanded="false" aria-label="Menu">${icon("menu")}</button></div>`;
const menu=document.getElementById('menu');
function toggleMenu(open){menu.setAttribute('aria-expanded',open);header.classList.toggle('open',open);menu.innerHTML=icon(open?'close':'menu')}
menu.onclick=()=>toggleMenu(!header.classList.contains('open'));
document.addEventListener('click',e=>{if(header.classList.contains('open')&&!e.composedPath().includes(menu))toggleMenu(false)});
document.addEventListener('keydown',e=>{if(e.key==='Escape' && header.classList.contains('open')) {toggleMenu(false);menu.focus()}});
const footer=document.querySelector('footer');
if(footer) footer.innerHTML=`<div class="wrap foot">${brand}<a href="${repo}/blob/main/LICENSE">MIT License</a><a href="https://doi.org/10.5281/zenodo.25116055">Project DOI</a><a href="${siteRoot}quick-start/results.html#cite">Cite MODENA</a><a href="${repo}">GitHub</a></div>`;
document.querySelectorAll('[data-icon]').forEach(el=>el.outerHTML=icon(el.dataset.icon));
document.querySelectorAll('.command').forEach(block=>{
 const copy=document.createElement('button');
 const code=block.querySelector('code');
 copy.className='copy';copy.innerHTML=icon('copy');copy.setAttribute("aria-label","Copy "+(block.dataset.label||'command'));
 copy.title='Copy to clipboard';block.append(copy);
 const status=document.createElement('span'); status.className='copyStatus';status.setAttribute('role','status');block.append(status);
 let timer;copy.onclick=async()=>{
   clearTimeout(timer);
   try {await navigator.clipboard.writeText(code.textContent.trim());copy.innerHTML=icon('check');status.textContent='Copied'}
   catch {const range=document.createRange();range.selectNodeContents(code);const sel=getSelection();sel.removeAllRanges();sel.addRange(range);status.textContent='Selected for copying'}
   timer=setTimeout(()=>{status.textContent='';copy.innerHTML=icon('copy')},1950)
 }
});
