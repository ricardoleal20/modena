(() => {
  "use strict";
  const byId = id => document.getElementById(id);
  const scene = byId("scene");
  const sceneContext = scene.getContext("2d");
  const output = document.querySelector(".frame output");
  const map = byId("map");
  const cell = byId("cell");
  const instrument = window.createParticleInstrument(cell,map,window.modenaArgonRun);
  const wave = window.createSurfaceWave(byId("surface-wave"));
  const reduced = matchMedia("(prefers-reduced-motion: reduce)");
  let selected = null;
  let orbit = .285;
  let swell = .24;
  let previous;
  let loop;
  let visible = true;
  let lastDraw = -1;
  let size;
  function resize() {
    const {width,height} = scene.getBoundingClientRect();
    const ratio = Math.min(devicePixelRatio || 1,2);
    scene.width = Math.round(width*ratio);
    scene.height = Math.round(height*ratio);
    size = {width,height};
    lastDraw = -1;
    paint();
  }
  function paint() {
    if(!size || !size.width || !size.height) return;
    const progress = selected ?? (10-10*Math.cos(2*Math.PI*orbit));
    if(lastDraw===progress) return;
    lastDraw = progress;
    const {width,height}=size;
    sceneContext.setTransform(scene.width/width,0,0,scene.height/height,0,0);
    sceneContext.clearRect(0,0,width,height);
    sceneContext.save();
    window.drawStrata(sceneContext,width,height,progress);
    sceneContext.restore();
    instrument.draw(progress);
    const step = Math.round(progress*100);
    output.textContent = String(step).padStart(4,"0");
    map.setAttribute("aria-valuenow",step);
  }
  function tick(now) {
    const delta=previous===undefined?0:now-previous;
    previous=now;
    if(selected===null) orbit = (orbit+delta/7200)%1;
    swell = (swell+delta/5600)%1;
    if(visible) paint();
    wave?.draw(swell);
    loop=requestAnimationFrame(tick);
  }
  function sync() {
    cancelAnimationFrame(loop);
    previous=undefined;
    const enabled=!document.hidden && !reduced.matches;
    wave?.setActive(enabled);
    if(enabled) loop=requestAnimationFrame(tick);
    paint();
  }
  function inspect(progress) {
    selected=Math.max(0,Math.min(20,progress));
    paint();
  }
  function release() {
    if(selected===null) return;
    const phase=Math.acos(1-selected/10)/(2*Math.PI);
    orbit=orbit>.5?1-phase:phase;
    selected=null;
    paint();
  }
  function mapRow(e) {
    const rect=map.getBoundingClientRect();
    const y=e.clientY-rect.top-25;
    const heatHeight=Math.round((rect.height-80)*.33);
    const left=rect.width<400?37:43;
    const x=e.clientX-rect.left;
    if(x<left || x>rect.width-13 || y<0 || y>=heatHeight) return null;
    return Math.floor(y*21/heatHeight);
  }
  let resume;
  map.addEventListener("pointermove",e=>{
    if(e.pointerType!=="mouse") return;
    const row=mapRow(e);
    if(row===null) release();
    else inspect(row);
  });
  map.addEventListener("pointerleave",e=>{
    if(e.pointerType==="mouse") release();
  });
  map.addEventListener("pointerdown",e=>{
    const row=mapRow(e);
    if(row===null) return;
    clearTimeout(resume);
    inspect(row);
    if(e.pointerType!=="mouse") resume=setTimeout(release,3000);
  });
  map.addEventListener("keydown",e=>{
    const here=Math.round(lastDraw);
    const choices={ArrowDown:here+1,ArrowRight:here+1,ArrowUp:here-1,ArrowLeft:here-1,Home:0,End:20};
    if(e.key==="Escape") release();
    if(!Object.hasOwn(choices,e.key)) return;
    e.preventDefault();
    clearTimeout(resume);
    inspect(choices[e.key]);
  });
  map.addEventListener("blur",release);
  const observer=new ResizeObserver(resize);
  observer.observe(scene);
  observer.observe(map);
  const visibility = new IntersectionObserver(entries=>{
    for(const entry of entries) entry.target.dataset.visible=String(entry.isIntersecting);
    visible = [scene,map].some(el=>el.dataset.visible==="true");
  });
  visibility.observe(map);
  visibility.observe(scene);
  document.addEventListener("visibilitychange",sync);
  reduced.addEventListener("change",sync);
  resize();
  sync();
})();
