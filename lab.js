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
  // Integration time always advances. Fade only the cursor at the seam so
  // the final state never gets interpolated into the initial crystal.
  const sweep = 16000;
  const edge = 410;
  const cycle = sweep + 2*edge;
  const launch = document.querySelector(".open-frame");
  let elapsed = edge + .52*sweep;
  let lastAlpha = -1;
  function playback() {
    if(selected!==null) return {progress:selected, alpha:1};
    const progress=20*Math.max(0,Math.min(1,(elapsed-edge)/sweep));
    const f=Math.min(1,elapsed/300,(cycle-elapsed)/300);
    return {progress, alpha:f*f*(3-2*f)};
  }
  let swell = .24;
  let previous;
  let loop;
  const legend = output.closest(".legend");
  const visible = new Set([scene, cell, map, legend]);
  let lastWave = -Infinity;
  let lastStep = -1;
  let lastDraw = -1;
  let size;
  function resize() {
    const {width,height} = scene.getBoundingClientRect();
    const ratio = Math.min(devicePixelRatio || 1,2,3600/width);
    scene.width = Math.round(width*ratio);
    scene.height = Math.round(height*ratio);
    size = {width,height};
    lastDraw = lastStep = -1;
    paint();
  }
  function paint() {
    if(!size || !size.width || !size.height) return;
    const {progress,alpha}=playback();
    if(lastDraw===progress && lastAlpha===alpha) return;
    if(lastAlpha!==alpha){
      legend.style.setProperty("--cursor",String(alpha));
      cell.style.opacity=String(.28+.72*alpha);
      map.style.opacity=String(.48+.52*alpha);
      lastAlpha=alpha;
    }
    lastDraw = progress;
    const {width,height}=size;
    if (visible.has(scene)) {
      sceneContext.setTransform(scene.width/width,0,0,scene.height/height,0,0);
      sceneContext.clearRect(0,0,width,height);
      window.drawStrata(sceneContext,width,height,progress,alpha);
    }
    instrument.draw(progress,visible.has(cell),visible.has(map));
    const step = Math.round(progress*100);
    if(step !== lastStep) {
      const nearest=Math.round(progress*10)*10;
      if(launch.dataset.step!==String(nearest)){
        launch.dataset.step=String(nearest);
        launch.href="workbench.html?step="+nearest+"&atom=236&view=radial";
      }
      if(visible.has(legend)) {
        output.textContent = String(step).padStart(4,"0");
        legend.style.setProperty("--fraction",String(progress/20));
      }
      if(visible.has(map)) map.setAttribute("aria-valuenow",step);
      lastStep=step;
    }
  }
  function tick(now) {
    const delta=previous===undefined?0:Math.min(50,now-previous);
    previous=now;
    if(selected===null) elapsed = (elapsed+delta)%cycle;
    swell = (swell+delta/11600)%1;
    if(visible.size) paint();
    if(now-lastWave>=1000/25) {
      wave?.draw(swell);
      lastWave=now;
    }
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
    elapsed=edge+selected/20*sweep;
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
    if(e.key==="Escape") { release(); return; }
    if(!Object.hasOwn(choices,e.key)) return;
    e.preventDefault();
    clearTimeout(resume);
    inspect(choices[e.key]);
  });
  map.addEventListener("blur",release);
  const observer=new ResizeObserver(resize);
  observer.observe(scene);
  observer.observe(map);
  observer.observe(cell);
  const visibility = new IntersectionObserver(entries=>{
    for(const entry of entries) {
      if(entry.isIntersecting) visible.add(entry.target);
      else visible.delete(entry.target);
    }
    lastDraw = lastStep = -1;
    if(visible.size) paint();
  },{rootMargin:"65px 0px"});
  [scene,legend,cell,map].forEach(node=>visibility.observe(node));
  document.fonts?.ready.then(()=>{ lastDraw=-1; paint(); });
  document.addEventListener("visibilitychange",sync);
  reduced.addEventListener("change",sync);
  resize();
  sync();
})();
