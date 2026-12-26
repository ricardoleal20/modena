/* Offline instruments for the argon example. Positions and histograms share a frame index. */
(() => {
  "use strict";

  const grid = "#423750";
  const muted = "#bdb4cf";
  const white = "#f4eefa";
  const orange = "#ff996c";
  const mono = 'Plex, ui-monospace, "SFMono-Regular", Menlo, Consolas, monospace';
  const tracked = 235; // Human-facing atom number 236 in the XYZ file.
  const maxElevation = 0.43;

  function line(ctx, x1, y1, x2, y2, color, width = 1) {
    ctx.beginPath();
    ctx.moveTo(x1, y1);
    ctx.lineTo(x2, y2);
    ctx.strokeStyle = color;
    ctx.lineWidth = width;
    ctx.stroke();
  }

  function text(ctx, value, x, y, color, align = "left", size = 10) {
    ctx.fillStyle = color;
    ctx.font = size + "px " + mono;
    ctx.textAlign = align;
    ctx.textBaseline = "middle";
    ctx.fillText(value, x, y);
  }

  function viewport(canvas, ctx) {
    const { width, height } = canvas.getBoundingClientRect();
    if (!width || !height) return null;
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    const pw = Math.round(width * dpr), ph = Math.round(height * dpr);
    const resized = canvas.width !== pw || canvas.height !== ph;
    if (resized) { canvas.width = pw; canvas.height = ph; }
    ctx.setTransform(pw / width, 0, 0, ph / height, 0, 0);
    return { width, height, resized };
  }

  function wrap(value, box) {
    return value - box * Math.floor(value / box);
  }

  function trajectoryCache({frames, box}) {
    const offsets = frames.map((frame, i) => {
      const next = frames[Math.min(i + 1, frames.length - 1)];
      return frame.map((point, atom) => point.map((value, axis) => {
        const delta = next[atom][axis] - value;
        return delta - box * Math.round(delta / box);
      }));
    });
    return {
      offsets,
      bodies: frames[0].map((_, index) => ({index, x: 0, y: 0, depth: 0})),
      trackedPath: frames.map(frame => frame[tracked].map(value => wrap(value, box)))
    };
  }

  function projection(width, height, box, fraction) {
    const azimuth = 0.23 + 0.9 * fraction;
    const elevation = 0.32 + (maxElevation - 0.32) * Math.sin(Math.PI * fraction);
    const ca = Math.cos(azimuth), sa = Math.sin(azimuth);
    const ce = Math.cos(elevation), se = Math.sin(elevation);
    function camera(x, y, z) {
      const toward = sa * x + ca * y;
      return { x: ca * x - sa * y, y: se * toward - ce * z, depth: ce * toward + se * z };
    }
    // Use one scale for the whole orbit, so apparent cell size stays tied to σ.
    const spanX = Math.SQRT2 * box;
    const spanY = (Math.cos(maxElevation) + Math.sin(maxElevation) * Math.SQRT2) * box;
    const scale = Math.min((width - 52) / spanX, (height - 35) / spanY);
    const maxDepth = (ce * (ca + sa) + se) * box / 2;
    function write(x, y, z, out) {
      x -= box / 2; y -= box / 2; z -= box / 2;
      const toward = sa * x + ca * y;
      out.x = width / 2 + (ca * x - sa * y) * scale;
      out.y = height / 2 - 3 + (se * toward - ce * z) * scale;
      out.depth = (ce * toward + se * z) / maxDepth;
      return out;
    }
    const project = point => write(point[0], point[1], point[2], {});
    return { camera, project, write, scale };
  }

  function paintCell(ctx, project, box) {
    // Light rulings sit in the physical z=0 plane. All cube edges use the same projection.
    for (let n = 1; n < 8; n++) {
      const v = box * n / 8;
      const a = project([0,v,0]), b = project([box,v,0]);
      const c = project([v,0,0]), d = project([v,box,0]);
      line(ctx, a.x,a.y,b.x,b.y, "#362842", 0.75);
      line(ctx, c.x,c.y,d.x,d.y, "#362842", 0.75);
    }
    const corners = Array.from({length:8}, (_, n) => [
      (n & 1) ? box : 0, (n & 2) ? box : 0, (n & 4) ? box : 0
    ]).map(project);
    for (let i = 0; i < 8; i++) {
      for (const bit of [1,2,4]) {
        if (i & bit) continue;
        const j = i | bit, a = corners[i], b = corners[j];
        line(ctx,a.x,a.y,b.x,b.y,i === 0 ? "#4a3e60" : "#6a5780",0.95);
      }
    }
    return corners;
  }

  function makeSprite(stage, selected) {
    const sprite = document.createElement("canvas");
    sprite.width = sprite.height = 32;
    const c = sprite.getContext("2d");
    const t = (stage + 1) / 10;
    const light = Math.round(126 + t * 113);
    const center = Math.round(78 + t * 78);
    const fill = c.createRadialGradient(11,8,1.5,16,16,14);
    fill.addColorStop(0, selected ? "#fff0bd" : "rgb(" + light + "," + Math.min(255,light+16) + "," + Math.min(255,light+25) + ")");
    fill.addColorStop(0.48, selected ? "#ffae76" : "rgb(" + Math.round(center*.69) + "," + Math.round(center*1.26) + "," + Math.round(center*1.45) + ")");
    fill.addColorStop(1, selected ? "#b04d32" : "#2d536c");
    c.fillStyle=fill;
    c.beginPath(); c.arc(16,16,14,0,Math.PI*2); c.fill();
    return sprite;
  }

  function paintOrientation(ctx, width, height, scale, camera) {
    const ox = 32, oy = height - 26;
    [[1,0,0,"x"],[0,1,0,"y"],[0,0,1,"z"]].forEach(([x,y,z,name]) => {
      const dir = camera(x,y,z);
      line(ctx,ox,oy,ox+dir.x*20,oy+dir.y*20,"#829bae",1);
      text(ctx,name,ox+dir.x*29,oy+dir.y*29,muted,"center",9);
    });
    const ex=width-15, ey=height-13;
    line(ctx,ex-scale,ey,ex,ey,muted);
    line(ctx,ex-scale,ey-3,ex-scale,ey+2,muted);
    line(ctx,ex,ey-3,ex,ey+2,muted);
    text(ctx,"1 σ",ex-scale/2,ey-10,muted,"center",10);
  }

  function drawParticles(ctx, size, data, progress, sprites, cache) {
    const {width,height} = size;
    const {frames,box} = data;
    const i = Math.floor(progress), t = progress-i;
    const first=frames[i], offsets=cache.offsets[i];
    const {camera,project,write,scale}=projection(width,height,box,progress/(frames.length-1));
    ctx.clearRect(0,0,width,height);
    const corners=paintCell(ctx,project,box);
    const bodies=cache.bodies;
    let trackedCenter;
    for (const body of bodies) {
      const a=first[body.index], delta=offsets[body.index];
      const x=wrap(a[0]+t*delta[0],box), y=wrap(a[1]+t*delta[1],box), z=wrap(a[2]+t*delta[2],box);
      write(x,y,z,body);
      if(body.index===tracked) trackedCenter=[x,y,z];
    }
    bodies.sort((a,b)=>a.depth-b.depth);
    const path=cache.trackedPath.slice(Math.max(0,i-6),i+1);
    path.push(trackedCenter);
    for(let k=1;k<path.length;k++){
      const prev=path[k-1], curr=path[k];
      if(prev.some((v,j)=>Math.abs(v-curr[j])>box/2)) continue;
      const a=project(prev), b=project(curr);
      line(ctx,a.x,a.y,b.x,b.y,"rgba(255,158,103,"+(0.2+0.78*k/path.length)+")",1.65);
    }
    const baseRadius = Math.max(2, Math.min(5.3,scale*0.128));
    for(const body of bodies){
      const stage=Math.max(0,Math.min(8,Math.floor((body.depth+1)*4.5)));
      const radius=baseRadius*(0.97+0.15*body.depth);
      const sprite=body.index===tracked ? sprites[9] : sprites[stage];
      const d=radius*2.3;
      ctx.drawImage(sprite,body.x-d/2,body.y-d/2,d,d);
    }
    for (const near of [3,5,6]) {
      const a=corners[near], b=corners[7];
      line(ctx,a.x,a.y,b.x,b.y,"rgba(139,174,191,.63)",1);
    }
    const target=project(trackedCenter);
    const dx=target.x>width-102?-31:31;
    const lx=target.x+dx, ly=Math.max(14,target.y-22);
    ctx.strokeStyle=orange;ctx.lineWidth=1;
    ctx.beginPath();ctx.arc(target.x,target.y,baseRadius+2.5,0,Math.PI*2);ctx.stroke();
    line(ctx,target.x+Math.sign(dx)*5,target.y-5,lx,ly,orange,.9);
    const boxX=dx>0?lx:lx-53;
    ctx.fillStyle="rgba(28,19,38,.94)";
    ctx.beginPath();
    if(ctx.roundRect) ctx.roundRect(boxX,ly-9,55,18,4);
    else ctx.rect(boxX,ly-9,55,18);
    ctx.fill();
    text(ctx,"Ar / 236",boxX+3,ly,orange,"left",10);
    paintOrientation(ctx,width,height,scale,camera);
  }

  const colorStops = [
    [0,[18,40,65]], [.37,[42,77,128]], [.85,[96,134,183]], [1.15,[158,164,203]],
    [1.45,[209,200,203]], [1.8,[250,204,159]], [2.35,[246,149,100]],
    [3.2,[218,94,73]], [6.5,[130,48,62]]
  ];
  function intensity(v) {
    const i=colorStops.findIndex(stop=>stop[0]>=v);
    if(i===0) return colorStops[0][1];
    if(i<0) return colorStops.at(-1)[1];
    const [lo,a]=colorStops[i-1], [hi,b]=colorStops[i];
    return a.map((n,k)=>Math.round(n+(b[k]-n)*(v-lo)/(hi-lo)));
  }
  function mapImage(traces) {
    const map=document.createElement("canvas");
    map.width=traces[0].length;map.height=traces.length;
    const c=map.getContext("2d"), pixels=c.createImageData(map.width,map.height);
    traces.forEach((row,j)=>row.forEach((g,k)=>{
      const at=(j*map.width+k)*4;pixels.data.set(intensity(g),at);pixels.data[at+3]=255;
    }));
    c.putImageData(pixels,0,0);
    return map;
  }

  function mapLayout(size, data, minG, maxG) {
    const {width:w,height:h}=size, narrow=w<400;
    const left=narrow?37:43, right=w-13, span=right-left;
    const top=25, bottom=h-28, gap=27;
    const heatHeight=Math.round((bottom-top-gap)*0.33);
    const row=heatHeight/data.frames.length, profileTop=top+heatHeight+gap;
    // One signed scale resolves fluctuations near zero and includes the large initial lattice peaks.
    const transform=g=>Math.asinh(g/.025);
    const lower=transform(minG), upper=transform(maxG);
    const ry=g=>bottom-(bottom-profileTop)*(transform(g)-lower)/(upper-lower);
    const rMin=data.radii[0], rMax=data.radii.at(-1);
    const rx=r=>left+(r-rMin)/(rMax-rMin)*span;
    return {w,h,narrow,left,right,span,top,bottom,heatHeight,row,profileTop,rx,ry,minG,maxG,xBins:data.radii.map(rx)};
  }

  function mapBackdrop(canvas,layout,data,map) {
    const {w,h,narrow,left,right,span,top,bottom,heatHeight,row,profileTop,rx,ry,minG,maxG}=layout;
    const layer=document.createElement("canvas");
    layer.width=canvas.width; layer.height=canvas.height;
    const c=layer.getContext("2d");
    c.scale(layer.width/w,layer.height/h);
    text(c,"STEP",left-6,12,muted,"right");
    const keyW=narrow?60:83,keyLeft=right-keyW-28;
    text(c,"g(r)   0",keyLeft-5,12,muted,"right",10);
    const key=c.createLinearGradient(keyLeft,0,keyLeft+keyW,0);
    for(const [g,rgb] of colorStops)key.addColorStop(g/6.5,"rgb("+rgb.join(",")+")");
    c.fillStyle=key;c.fillRect(keyLeft,9,keyW,6);
    text(c,"6.5",keyLeft+keyW+5,12,muted,"left",10);
    c.imageSmoothingEnabled=false;
    c.drawImage(map,left,top,span,heatHeight);
    c.imageSmoothingEnabled=true;
    for(const i of [0,5,10,15,20]){
      const y=top+(i+.5)*row;
      text(c,data.steps[i],left-6,y,muted,"right",narrow?9:10);
      line(c,left-3,y,left,y,muted,.8);
    }
    text(c,"Δg(r)",left-6,profileTop-12,muted,"right",10);
    for(const g of [minG,-.5,-.1,0,.1,.5,2,maxG]){
      const y=ry(g);
      if(g===0) c.setLineDash([4,4]);
      line(c,left,y,right,y,g===0?"#a9beca":grid,g===0?1:.7);
      c.setLineDash([]);
      text(c,g,left-6,y,g===0?white:muted,"right",9);
    }
    for(const r of [1,1.5,2,2.5,3]){
      const x=rx(r);line(c,x,bottom,x,bottom+3,muted,.8);text(c,r,x,bottom+12,muted,"center",10);
    }
    text(c,"r / σ",right,h-5,white,"right",10);
    return layer;
  }

  function paintMap(c,layout,backdrop,data,profiles,progress) {
    const {w,h,narrow,left,right,top,bottom,row,profileTop,xBins,ry}=layout;
    const frame=Math.floor(progress), next=Math.min(frame+1,data.traces.length-1);
    const t=progress-frame, activeY=top+(progress+.5)*row;
    c.clearRect(0,0,w,h);
    c.drawImage(backdrop,0,0,w,h);
    line(c,left,activeY,right,activeY,"#21182c",2.6);
    c.setLineDash([4,4]);line(c,left,activeY,right,activeY,"#fff0d7",1.2);c.setLineDash([]);
    c.beginPath();c.moveTo(right+5,activeY-4);c.lineTo(right-2,activeY);c.lineTo(right+5,activeY+4);c.closePath();c.fillStyle=orange;c.fill();
    const step=data.steps[frame]+t*(data.steps[next]-data.steps[frame]);
    text(c,"STEP "+String(Math.round(step)).padStart(4,"0"),left,profileTop-12,white,"left",10);
    const sample=(step-profiles.steps[0])/(profiles.steps[1]-profiles.steps[0]);
    const lower=Math.floor(sample), blend=sample-lower;
    const a=profiles.traces[lower], b=profiles.traces[Math.min(lower+1,profiles.traces.length-1)];
    const curve=new Path2D();
    let peak=-Infinity, peakX=left, trough=Infinity, troughX=left;
    for(let i=0;i<a.length;i++){
      const g=a[i]+blend*(b[i]-a[i]), x=xBins[i], y=ry(g);
      if(i) curve.lineTo(x,y); else curve.moveTo(x,y);
      if(g>peak){peak=g;peakX=x;}
      if(g<trough){trough=g;troughX=x;}
    }
    const zero=ry(0);
    const area=new Path2D(curve);area.lineTo(right,zero);area.lineTo(left,zero);area.closePath();
    const split=(zero-profileTop)/(bottom-profileTop);
    const ink=c.createLinearGradient(0,profileTop,0,bottom);
    ink.addColorStop(split,orange);ink.addColorStop(split,"#8ec8ef");
    const fill=c.createLinearGradient(0,profileTop,0,bottom);
    fill.addColorStop(0,"#ff966c70");
    fill.addColorStop(split,"#ff966c18");
    fill.addColorStop(split,"#8ec8ef18");
    fill.addColorStop(1,"#8ec8ef59");
    c.fillStyle=fill;c.fill(area);
    c.strokeStyle=ink;c.lineWidth=narrow?1.7:2;c.lineJoin="round";c.stroke(curve);
    for(const [x,g,color] of [[peakX,peak,"#ffce9e"],[troughX,trough,"#b6deff"]]){
      c.fillStyle=color;
      c.globalAlpha=.18;
      c.beginPath();c.arc(x,ry(g),6,0,Math.PI*2);c.fill();
      c.globalAlpha=1;
      c.beginPath();c.arc(x,ry(g),2.8,0,Math.PI*2);c.fill();
    }
    text(c,"MAX +"+peak.toFixed(2)+"   MIN "+trough.toFixed(2),right,profileTop-12,muted,"right",10);
  }

  window.createParticleInstrument = function createParticleInstrument(particles,mapCanvas,data) {
    const particleCtx=particles.getContext("2d");
    const mapCtx=mapCanvas.getContext("2d");
    if(!particleCtx || !mapCtx) throw new Error("Canvas 2D is unavailable");
    const sprites=Array.from({length:10},(_,i)=>makeSprite(i,i===9));
    const trajectory=trajectoryCache(data);
    const map=mapImage(data.traces);
    const measured=window.modenaRadialProfiles;
    const mean=data.radii.map((_,i)=>measured.traces.reduce((sum,trace)=>sum+trace[i],0)/measured.traces.length);
    const profiles={steps:measured.steps,traces:measured.traces.map(trace=>trace.map((g,i)=>g-mean[i]))};
    const minG=Math.floor(Math.min(...profiles.traces.map(trace=>Math.min(...trace))));
    const maxG=5*Math.ceil(Math.max(...profiles.traces.map(trace=>Math.max(...trace)))/5);
    let mapGeometry, backdrop;
    let particleProgress=-1, mapProgress=-1;
    return {
      draw(progress, showCell = true, showMap = true) {
        const p=Math.min(data.frames.length-1,Math.max(0,progress));
        const particleSize=showCell && viewport(particles,particleCtx);
        if(particleSize && (particleSize.resized || particleProgress!==p)){
          drawParticles(particleCtx,particleSize,data,p,sprites,trajectory);
          particleProgress=p;
        }
        const mapSize=showMap && viewport(mapCanvas,mapCtx);
        if(mapSize && (mapSize.resized || mapProgress!==p)){
          if(!backdrop || mapSize.resized){
            mapGeometry=mapLayout(mapSize,data,minG,maxG);
            backdrop=mapBackdrop(mapCanvas,mapGeometry,data,map);
          }
          paintMap(mapCtx,mapGeometry,backdrop,data,profiles,p);
          mapProgress=p;
        }
      }
    };
  };
})();
