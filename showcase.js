// Present the actual offline Workbench report in a smaller, single-pane layout.
// Data, navigation, particle projection, playback and chart math stay in the report.
(() => {
  'use strict';
  const frame = document.getElementById('workbench-demo');
  const step = document.getElementById('wb-step');
  const hint = document.getElementById('wb-hint');
  const open = document.querySelector('.open-report');
  const reduced = matchMedia('(prefers-reduced-motion: reduce)');
  const notes = {
    scene: hint.textContent,
    analysis: 'Compare a time series with its histogram, or pick a point to jump to that frame.',
    list: 'Search by atom number and select a row to follow that atom in the cell.'
  };
  // Style just the embedded instance. The downloadable report remains unchanged.
  const layout = `
    :root{--pad:18px;--ink:#f8f2ff;--sub:#c9c0d5;--teal:#ffcaab;--line:#49394e;--tint:#432d42;--paper:#241b2d}
    body{overflow:hidden;color:var(--ink);background:#1b1524}
    body > header{display:flex;width:100%;height:52px;align-items:stretch;background:#201928;padding:0 15px;border-color:var(--line)}
    header .brand,header .actions,footer,#inspector,#stats,#source,#expand,#choose svg{display:none!important}
    header nav{height:100%;width:100%;gap:20px;justify-content:flex-start;order:0}
    header nav button{height:100%;padding:0 6px;color:var(--sub);font-weight:500;font-size:14px;gap:8px}
    nav button[aria-pressed=true]{color:var(--teal)}
    nav button[aria-pressed=true]:after{height:2px}
    button:hover{color:var(--teal);background:#392940}
    body main,body[data-section] main{display:flex;flex-direction:column;height:calc(100dvh - 52px);min-height:0}
    body[data-section] #view{height:auto;flex:1;display:flex;min-height:0}
    #space{background:#10242d}
    #space::after{content:'';pointer-events:none;position:absolute;inset:0;box-shadow:inset 0 0 80px #120d2380;z-index:-1}
    #world{touch-action:pan-y;filter:saturate(.89)}
    #space .label{max-width:72%;top:17px;left:18px}
    #space h1{font-size:17px}
    .label #choose{padding:0;pointer-events:none}
    #subtitle{font-size:12px}
    #legend{font-size:12px}
    #call{font-size:12px}
    #space .hud{top:16px;right:14px}
    .transport{height:56px;flex:none;background:#201928;border-top:1px solid var(--line);padding:0 14px;gap:8px}
    .transport button,#counter b{color:var(--ink)}
    .transport .icon{width:32px;height:34px}
    #play{background:var(--teal);color:#2d1623;border:0;width:34px;height:34px;min-height:34px}
    #loop[aria-pressed=true]{color:var(--teal)}
    #scrub{margin:0 10px}
    #scrub::-webkit-slider-runnable-track{height:4px;background:linear-gradient(to right,var(--teal) var(--fill),#55455d var(--fill))}
    #scrub::-webkit-slider-thumb{height:12px;width:12px;margin-top:-4px;box-shadow:none}
    #scrub::-moz-range-track{background:#55455d}
    #speed,#metric,#filter{border-color:var(--line);color:var(--ink);background-color:#2b2134;color-scheme:dark}
    #metric{padding-left:8px;border-radius:5px}
    #speed{background:none;appearance:auto;padding:0 5px;color:var(--sub);font-size:13px;min-height:29px}
    #speed option, #metric option{background:#261e2e;color:white}
    body[data-section="scene"] #plot{display:none}
    body:not([data-section="scene"]) #space{display:none}
    body[data-section]:not([data-section="scene"]) #view{flex:none;order:3;height:56px}
    body[data-section="analysis"] #plot,body[data-section="list"] #particles{order:0;flex:1;height:auto;min-height:0;border:0}
    .segments button[aria-pressed=true]{background:#483140;color:var(--teal)}
    .graphTop{padding:12px 16px;gap:8px}
    #curve{filter:invert(1) hue-rotate(180deg)}
    #plot #paper{background:#191421}
    #tooltip{color:#fff;background:#38273e}
    #stats{display:none}
    #atomRows,#grid{scrollbar-color:#68506f #211a29}
    th{background:#281f32}
    tr.chosen{color:var(--teal)}
    body.full #view{background:#1b1524}
    body.full #expand{display:flex!important}
    body.full #world{touch-action:pan-y}
    body.full #space{display:block}
    @media(max-width:570px){
      body > header{padding:0 11px}
      header nav{justify-content:space-around;gap:6px}
      header nav button{font-size:13px;gap:5px;padding-inline:2px}
      header nav button svg{width:15px;height:15px}
      .transport{gap:3px;padding:0 9px}
      #counter{font-size:11px;margin:0}
      .transport .icon{width:27px}
      #speed{width:49px;font-size:12px;padding:0 1px}
      #scrub{margin-inline:8px}
      #space .label{top:12px;left:12px}
      #space .hud{top:10px;right:10px}
      #legend{font-size:11px}
      .graphTop{padding:8px 10px}
      #filter{width:150px}
      #particles h2{font-size:14px}
      #particles th,#particles td{font-size:11px;padding-inline:6px}
      td button{font-size:12px}
    }
    @media(max-width:445px){header nav button svg,#loop{display:none}#speed{display:none}}
    @media(max-width:350px){#counter{display:none}header nav button{font-size:12px}}
    @media(prefers-reduced-motion:no-preference){
      #space,#plot,#particles{animation:appear .32s ease-out}
      @keyframes appear{from{opacity:.35;transform:translateY(3px)}}
    }
  `;
  frame.addEventListener('load', () => {
    const doc=frame.contentDocument;
    const get=id=>doc?.getElementById(id);
    if(!get('scrub') || !get('world'))return;
    const style=doc.createElement('style');
    style.textContent=layout;
    doc.head.append(style);
    // Leave wheel gestures to the host page. Native +/- controls zoom the cell.
    get('world').onwheel=null;
    get('choose').tabIndex=-1;
    get('choose').inert=true;
    const change=(id,value,type)=>{
      get(id).value=value;
      get(id).dispatchEvent(new Event(type));
    };
    change('pid',236,'change');
    change('scrub',100,'input');
    const play=get('play');
    const running=()=>play.getAttribute('aria-label')?.startsWith('Pause');
    const section=()=>doc.body.dataset.section || 'scene';
    const update = () => {
      const current = Number(get('scrub').value)*10;
      const pane=section();
      const query=new URLSearchParams({
        step:current, atom:get('pid').value, view:pane, metric:get('metric').value,
        mode:doc.querySelector('[data-mode][aria-pressed="true"]')?.dataset.mode || 'line'
      });
      open.href='workbench.html?'+query;
      step.textContent=String(current).padStart(4,'0');
      if(hint.textContent!==notes[pane]) hint.textContent=notes[pane];
    };
    const monitor=new MutationObserver(update);
    monitor.observe(get('step'),{childList:true,subtree:true,characterData:true});
    monitor.observe(doc.body,{attributes:true,attributeFilter:['data-section']});
    doc.addEventListener('change',update);
    doc.addEventListener('click',update);
    get('atomRows').addEventListener('click',e=>{
      if(e.target.closest('tr[data-j]'))doc.querySelector('[data-tab="scene"]').click();
    });
    let inView=false, auto=!reduced.matches;
    const sync=()=>{
      if(!inView||document.hidden){
        if(running())play.click();
      } else if(auto && !running() && !reduced.matches) play.click();
    };
    const stopAuto=()=>{auto=false;};
    doc.addEventListener('pointerdown',stopAuto,true);
    doc.addEventListener('keydown',stopAuto,true);
    doc.addEventListener('click',e=>{
      if(e.target.closest('[data-tab]') && running()) play.click();
    });
    new IntersectionObserver(entries=>{
      inView=entries[0].intersectionRatio>=.3;
      sync();
    },{threshold:[0,.3]}).observe(frame);
    document.addEventListener('visibilitychange',sync);
    reduced.addEventListener('change',()=>{if(reduced.matches && running())play.click();});
    update();
    frame.classList.add('ready');
    frame.previousElementSibling.hidden=true;
  });
  frame.src='argon-report.html';
})();
