'use strict';
// Orthographic software renderer. Depth testing keeps overlapping metal surfaces
// visible in the correct order, including on browsers without WebGL.
function geometryView(host, key) {
    host.stopView?.();
    host.classList.remove("overlayMode","showBeam");
    const sections = key === 'airframe';
    const jet = sections || key === 'aircraft';
    const loops = key === 'loops';
    const aperture = loops || key === 'directors';
    const custom = key === "grid" || key === "ring";
    const station = key === 'HBA48Tiles';
    const line = key === 'HBA_CBFM';
    const vivaldi = ['CBFMethod', 'MLCBFM', 'PerturbedInfArray'].includes(key);
    const plate = key === 'SquarePlate';
    const slots = key === 'TSA112';
    const model = meshes[key];
    const {v, t, cells} = model;
    // The exported values are magnitudes of complex centroid currents in A/m.
    if (!sections && !model.J) {
        const bytes = Uint8Array.from(atob(model.amps), c => c.charCodeAt(0));
        model.J = new Float32Array(bytes.buffer);
        model.peak = model.J.reduce((max,x) => Math.max(max,x),0);
    }
    let J = sections ? [] : model.J;
    const drive = jet ? "30 MHz · 1 V blade excitation · free space" : aperture ? '150 MHz · Gaussian voltage taper · 1 V centre · infinite PEC ground' : custom ? '150 MHz · port 1 driven at 1 V, all other voltages zero' : station ? '170 MHz · 1 V on odd ports 1–31 of the first tile' :
        slots ? '1 GHz · slot 29 driven, other gaps matched to 50 Ω' :
        plate ? '300 MHz · plane wave, reduced solution' :
        line ? '150 MHz · first voltage drive, 11 sites' :
        key === 'PerturbedInfArray' ? '1 GHz · centre tile repeated at broadside' :
        '1 GHz · first voltage drive, 21 ports';
    let range = slots || sections ? 75 : model.span;
    let surface = null, returnView;
    let peak = model.peak, field;
    const instant = new Float32Array(J.length);
    const diverging = Array.from({length:257},(_,i)=>{
        const a = Math.sqrt(Math.abs(i-128)/128);
        const end = i<128 ? [67,192,255] : [255,104,51];
        return [16,28,47].map((x,k)=>Math.round(x+(end[k]-x)*a));
    });
    function updatePhase() {
        const angle = field.angle*Math.PI/180;
        const re = Math.cos(angle)/127, im = -Math.sin(angle)/127;
        const v = field.vector;
        for (let i=0,k=field.axis; i<J.length; i++,k+=6) {
            const value = instant[i] = J[i]*(re*v[k]+im*v[k+3]);
            const a = Math.min(1,Math.max(0,1+20*Math.log10(Math.abs(value)/peak)/range));
            levels[i] = 128 + Math.round(128*Math.sign(value)*a);
        }
    }
    const levels = new Uint16Array(J.length);
    function rescale() {
        for (let i=0; i<J.length; i++) {
            const db = 20*Math.log10(J[i]/peak);
            levels[i] = Math.floor(256*Math.max(0, Math.min(.999999,1+db/range)));
        }
    }
    rescale();
    const views = jet ? ['Aircraft', 'Plan', 'Antenna', 'Engine'] : aperture ? ['Full array', 'Central nine', 'One element'] : station ? ['16-element tile', 'Full station', 'One element'] :
        vivaldi ? ['Three-element tile', 'Seven tiles', 'One element'] :
        line ? ['Centre sites', 'All 11 sites', 'One element'] : ['Oblique', 'Top'];
    const notes = jet ? [sections ? 'Curved PEC model · 17 sections · 19,504 triangles · colours show domains' : 'Curved mesh · 19,504 triangles · blade above the cabin'] : aperture ? [loops ? '289 rectangular loops · 1.50 m pitch' : '253 driven strips · 506 passive directors · 1.05 m pitch',
        'Detail from the full solution. All surrounding sites remain in the calculation.',
        loops ? '0.52 × 0.48 m loop with a feed on the lower rail.' : 'The 0.92 m driven strip sits below 0.84 and 0.78 m directors.'] : station ? [
        '16 crossed dipoles share one continuous 5 × 5 m screen. Adjacent tiles are separated by 15 cm.',
        '48 continuous screens separated by 15 cm gaps. Choose Fit for the entire station.',
        'One crossed dipole cropped from the full tile, with 1.25 m of screen. Feed heights are 432.5 and 442.5 mm.'] :
        vivaldi ? ['Three tapered slots on a 125 mm pitch. Only metal above the ground plane is shown. The mouths reach 350 mm above the ground plane.',
        'Seven groups of three elements on 500 mm tile centres. The infinite ground plane is implicit.',
        'Centre element cut from the connected sheet. Zoom to inspect the tapered slot and feed cavity.'] :
        line ? ['Three central sites at 0.8 m pitch, with two feeds at each site.',
        'Eleven sites above an implicit infinite ground plane, with the centre site first in the port ordering.',
        'Crossed dipole at the origin. Feed heights are 447.5 and 457.5 mm.'] :
        custom ? [key === 'grid' ? 'Nine crossed dipoles, 0.9 m pitch. Port 1 is at the centre.' : 'Six unevenly spaced crossed dipoles at 1 m radius. Port 1 is on the positive x axis.'] :
        [plate ? 'One metre square conducting plate. Toggle Mesh to see the triangles.' :
        '112 interconnected tapered slots. The two orientations share a conducting ground sheet.'];
    host.innerHTML = '<div class="viewButtons"></div><canvas tabindex="0" aria-label="Rotate the antenna geometry with the arrow keys. Use plus and minus to zoom."></canvas>' +
        '<div class="tools"><span>Drag to rotate</span><button aria-label="Zoom out">−</button><button aria-label="Zoom in">+</button><button>Reset</button></div><p class="caption"></p>';
    const canvas = host.querySelector('canvas');
    const ctx = canvas.getContext('2d');
    const choices = host.querySelector('.viewButtons');
    const tools = host.querySelectorAll('.tools button');
    const xyz = new Float32Array(3*v.length);
    let wire = false;
    let picked = null, tile = 0;
    let mode = 0, yaw, tilt, zoom, faces, offsets, centre, span, drag, frame;
    function preset(index) {
        mode = surface ? (station || line || vivaldi ? 1 : 0) : index;
        phase = 0;
        zoom = station && mode === 1 ? 1.25 ** 2 : 1;
        yaw = vivaldi ? 1.28 : line ? 0.43 : -0.65;
        tilt = jet ? .68 : vivaldi ? 0.20 : station ? 0.48 : 0.53;
        if ((plate || slots || custom || jet) && mode === 1) { yaw = 0; tilt = Math.PI/2; }
        if (aperture) tilt = loops ? .74 : mode === 2 ? .29 : .57;
        if (station && mode === 1) tilt = 0.66;
        if (jet && mode >= 2) tilt = mode === 2 ? .18 : -.22;
        if (station && mode === 2) tilt = 0.32;
        if (surface) { tilt = station ? .31 : .35; zoom=1; }
        offsets = station ? elements.slice(mode===1 ? 0 : tile*16, mode===1 ? 768 : tile*16+(mode===2 ? 1 : 16)) : [[0,0]];
        centre = jet ? [[19.735,0,1],[19.735,0,0],[10.18,0,2.4],[15.4,-5.5,-1.7]][mode] : aperture ? (loops ? [0,.22,.50] : [0,0,.84]) : station ? [[2.575,2.575,.21],[0,0,.2],[.7,.7,.24]][mode] :
            slots ? [.53125,.46875,.15] : [0,0,plate ? 0 : line || custom ? .33 : .17];
        if (station && mode !== 1) {
            const group = elements.slice(tile*16,tile*16+16);
            for (let j=0; j<2; j++) centre[j] = mode===0 ? (group[0][j]+group[15][j])/2 : group[0][j];
        }
        span = jet ? [49,59,6,9][mode] : aperture ? (loops ? [36.5,6.65,1.08] : [21.4,4.95,1.55])[mode] : station ? [7.6,58,1.96][mode] : vivaldi ? [.60,3.55,.59][mode] :
            line ? [2.65,9.25,1.17][mode] : custom ? (mode === 1 ? 4.25 : 3.8) : slots ? (mode === 1 ? 1.66 : 1.72) : 1.58;
        faces = [];
        for (let index=0; index<t.length; index++) {
            const [a,b,c] = t[index];
            const x = (v[a][0]+v[b][0]+v[c][0])/3;
            const y = (v[a][1]+v[b][1]+v[c][1])/3;
            if (aperture && mode) {
                const bound = (loops ? 1.50 : 1.05) * (mode === 1 ? 1.5 : .5);
                if (Math.max(Math.abs(x), Math.abs(y-centre[1])) > bound) continue;
            }
            if (vivaldi && (v[a][2]<0 || v[b][2]<0 || v[c][2]<0)) continue;
            if (vivaldi && Math.abs(y) > [.188,2,.0625][mode]) continue;
            if (line && Math.abs(x) > [1.19,5,.39][mode]) continue;
            faces.push([a*3,b*3,c*3,index]);
        }
        [...choices.children].forEach((el,i) => el.setAttribute('aria-pressed',mode===i));
        host.querySelector('.caption').textContent = notes[mode] || notes[0];
        if (surface) describeSurface();
        if (station) tileControl.hidden = mode === 1;
        draw();
    }
    const metal = [183,208,228];
    function draw() {
        if (field?.active) updatePhase();
        probe.textContent = surface ? (plate ? 'Relative bistatic RCS · see 2D cuts for dBsm' : 'Relative field · centroid approximation') : field?.active ? phaseInfo : info;
        const w = canvas.width = drag ? 640 : auto ? 920 : 1320;
        const h = canvas.height = w * 0.69 | 0;
        const image = ctx.createImageData(w,h);
        const pixels = new Uint32Array(image.data.buffer);
        const depth = new Float32Array(w*h).fill(-Infinity);
        picked = !surface && !drag && !auto ? new Int32Array(w*h).fill(-1) : null;
        const cs = Math.cos(yaw), sn = Math.sin(yaw), ct = Math.cos(tilt), st = Math.sin(tilt);
        const s = w * zoom / span * (surface ? (jet ? .93 : station ? .81 : .76) : 1);
        const mid = surface ? h*(field.fullSphere ? .52 : .745) : h/2;
        for (let i=0; i<v.length; i++) {
            const x = v[i][0], y = v[i][1], z = v[i][2]-centre[2];
            xyz[3*i] = s * (cs*x+sn*y);
            xyz[3*i+1] = -s * (st*(cs*y-sn*x)+ct*z);
            xyz[3*i+2] = s * (ct*(sn*x-cs*y)+st*z);
        }
        for (let k=0; k<offsets.length; k++) {
            const x=offsets[k][0]-centre[0], y=offsets[k][1]-centre[1];
            const ox=w/2+s*(cs*x+sn*y), oy=mid-s*st*(cs*y-sn*x), oz=s*ct*(sn*x-cs*y);
            if (station && (ox < -s || ox>w+s || oy< -s || oy>h+s)) continue;
            const site = mode===1 ? k : tile*16+k;
            const [first,end,start] = station ? cells[site] : [0,faces.length,0];
            for (let n=first;n<end;n++) {
                const f=faces[n], a=f[0], b=f[1], c=f[2];
                const ax=xyz[a]+ox, ay=xyz[a+1]+oy, az=xyz[a+2]+oz;
                const bx=xyz[b]+ox, by=xyz[b+1]+oy, bz=xyz[b+2]+oz;
                const cx=xyz[c]+ox, cy=xyz[c+1]+oy, cz=xyz[c+2]+oz;
                const left=Math.max(0,Math.ceil(Math.min(ax,bx,cx))),right=Math.min(w-1,Math.floor(Math.max(ax,bx,cx)));
                const top=Math.max(0,Math.ceil(Math.min(ay,by,cy))),bottom=Math.min(h-1,Math.floor(Math.max(ay,by,cy)));
                if (right<left || bottom<top) continue;
                const det=(bx-ax)*(cy-ay)-(cx-ax)*(by-ay);
                if (Math.abs(det)<.001) continue;
                const du=(cy-ay)/det, dv=(ay-by)/det;
                const sample = station ? start+n-first : f[3];
                const rgb = surface ? metal : (field?.active ? diverging : turbo)[sections ? 30 + (model.s[sample]*83)%206 : levels[sample]];
                const mesh = wire;
                for (let j=top;j<=bottom;j++) {
                    let u=du*(left-ax)+(ax-cx)*(j-ay)/det;
                    let q=dv*(left-ax)+(bx-ax)*(j-ay)/det;
                    for (let i=left;i<=right;i++,u+=du,q+=dv) {
                        if (u<-.00001 || q<-.00001 || u+q>1.00001) continue;
                        const at=j*w+i, z=az+u*(bz-az)+q*(cz-az);
                        if (z<depth[at]) continue;
                        depth[at]=z;
                        let shade=1;
                        if(surface) shade=.48+.51*Math.min(1,Math.abs(det)/(Math.abs(det)+.4*Math.abs((bx-ax)*(cz-az)-(cx-ax)*(bz-az))));
                        if(mesh && Math.min(u,q,1-u-q)<.027) shade*=.48;
                        if (picked) picked[at] = sample;
                        pixels[at]=0xff000000 | (rgb[2]*shade<<16) | (rgb[1]*shade<<8) | (rgb[0]*shade|0);
                    }
                }
            }
        }
        if (surface) {
            const z=(jet?2.3:station ? .48:plate?0:centre[2])-centre[2];
            const size = (station ? .46 : jet ? (field.fullSphere ? .3 : .36) : .39)*field.radius;
            const structure = pixels.slice();
            surface.render(pixels,depth,w,h,w/2,mid-s*ct*z,s*st*z,w*zoom*size,cs,sn,ct,st);
            // Keep the conducting surface visible under overlapping lobes.
            for(let i=0;i<pixels.length;i++) {
                const a=structure[i], b=pixels[i];
                if (!a || a===b) continue;
                const mix = shift=>Math.round(.76*((a>>>shift)&255)+.24*((b>>>shift)&255));
                pixels[i]=0xff000000|(mix(16)<<16)|(mix(8)<<8)|mix(0);
            }
        }
        ctx.putImageData(image,0,0);
    }
    function refresh() {
        cancelAnimationFrame(frame);
        frame=requestAnimationFrame(draw);
    }
    function rotate(dx,dy) {
        yaw+=dx;
        tilt=Math.max(jet ? -Math.PI/2 : .035,Math.min(Math.PI/2,tilt+dy));
        refresh();
    }
    function magnify(ratio) {
        zoom=Math.min(9,Math.max(.55,zoom*ratio));
        refresh();
    }
    canvas.onpointerdown=e=>{
        canvas.setPointerCapture(e.pointerId);
        drag=[e.clientX,e.clientY];
    };
    canvas.onpointermove=e=>{
        if (!drag) {
            inspectSurface(e);
            return;
        }
        if (e.clientX === drag[0] && e.clientY === drag[1]) return;
        stopSpin();
        rotate((e.clientX-drag[0])*.009,(e.clientY-drag[1])*.007);
        drag=[e.clientX,e.clientY];
    };
    canvas.onlostpointercapture=e=>{drag=null;draw();inspectSurface(e);};
    canvas.onkeydown=e=>{
        const arrows={ArrowLeft:[-.12,0],ArrowRight:[.12,0],ArrowUp:[0,.12],ArrowDown:[0,-.12]};
        if(arrows[e.key]) { stopSpin(); rotate(...arrows[e.key]); }
        else if(['+','=','-'].includes(e.key)) magnify(e.key==='-'?.8:1.25);
        else return;
        e.preventDefault();
    };
    tools[0].onclick=()=>magnify(.8);
    tools[1].onclick=()=>magnify(1.25);
    tools[2].onclick=()=>preset(mode);
    if (station) {
        const fit = document.createElement('button');
        fit.className='fitView';
        fit.textContent = 'Fit';
        fit.onclick = () => { preset(1); zoom = 1; refresh(); };
        host.querySelector('.tools').append(fit);
    }
    views.forEach((name,i)=>{
        const btn=document.createElement('button');
        btn.textContent=name;
        btn.onclick=()=>preset(i);
        choices.append(btn);
    });
    function toggle(label, fn) {
        const button = document.createElement('button');
        button.textContent = label;
        button.setAttribute('aria-pressed','false');
        button.onclick = () => {
            const active = button.getAttribute('aria-pressed') === 'false';
            button.setAttribute('aria-pressed',active);
            fn(active);
            draw();
        };
        host.querySelector('.tools').append(button);
    }
    toggle('Mesh', on => { wire = on; });
    const panel = document.createElement('div');
    panel.className = 'surfaceScale';
    panel.innerHTML = '<div class="scaleRow"><b>Surface |J|</b><label>Range <select aria-label="Surface current range"></select></label></div>' +
        '<div class="spectrum"></div><div class="scaleRow ticks"></div>' +
        '<p class="probe"></p><p class="drive"></p>';
    host.querySelector('.tools').after(panel);
    panel.querySelector('.drive').textContent = drive;
    const spectrum = panel.querySelector('.spectrum');
    // Build the same 256-entry MATLAB Turbo scale with no inline style or network calls.
    const ramp = document.createElement('canvas');
    ramp.width = 256;
    ramp.height = 1;
    const gradient = ramp.getContext('2d');
    turbo.forEach((rgb,i)=>{
        gradient.fillStyle = 'rgb('+rgb.join(',')+')';
        gradient.fillRect(i,0,1,1);
    });
    spectrum.append(ramp);
    const probe = panel.querySelector('.probe');
    panel.hidden = sections;
    let info = sections ? '' : (jet ? 'Full MoM peak ' : 'Peak ')+model.peak.toPrecision(4)+' A/m · Pause to sample';
    probe.textContent = info;
    function inspectSurface(event) {
        if (sections || !picked) return;
        const bounds = canvas.getBoundingClientRect();
        const i = Math.floor((event.clientX-bounds.left)*canvas.width/bounds.width);
        const j = Math.floor((event.clientY-bounds.top)*canvas.height/bounds.height);
        const value = (field?.active ? instant : J)[picked[j*canvas.width+i]];
        probe.textContent = value === undefined ? info :
            value.toPrecision(4)+' A/m  ·  '+(value ? (20*Math.log10(Math.abs(value)/peak)).toFixed(2) : '−∞')+' dB rel. peak';
    }
    const selector = panel.querySelector('select');
    for (const d of [40,60,65,75,90,120,140]) selector.add(new Option(d+' dB',d,false,d===range));
    const phaseInfo = 'Blue −  ·  Orange +   /   instantaneous component in A/m';
    function ticks() {
        if (surface) {
            panel.querySelector('.ticks').innerHTML = [1,.75,.5,.25,0].map(x=>'<span>'+(-x*surface.floor)+' dB</span>').join('');
            return;
        }
        if (field?.active) {
            panel.querySelector('.ticks').innerHTML = '<span>− peak</span><span>below −'+range+' dB</span><span>+ peak</span>';
            return;
        }
        panel.querySelector('.ticks').innerHTML = [1,.75,.5,.25,0].map(x=>
            '<span>'+(x ? '−'+(x*range) : '0 dB')+'</span>').join('');
    }
    ticks();
    selector.onchange=()=>{
        range=Number(selector.value);
        rescale();
        ticks();
        draw();
    };
    if (jet && !sections) {
        const compare = document.createElement('select');
        compare.setAttribute('aria-label','Aircraft current solution');
        compare.add(new Option('Full MoM','amps'));
        compare.add(new Option('CBFM + ACA','reduced'));
        compare.add(new Option('Complex difference','error'));
        compare.onchange = () => {
            const bytes = Uint8Array.from(atob(model[compare.value]), c => c.charCodeAt(0));
            J = new Float32Array(bytes.buffer);
            field.use(compare.value);
            rescale();
            draw();
        };
        panel.querySelector('b').replaceWith(compare);
    }
    const tileControl = document.createElement('label');
    if (station) {
        tileControl.textContent = 'Tile ';
        const select = document.createElement('select');
        for (let i=0;i<48;i++) select.add(new Option(i+1,i));
        select.onchange=()=>{tile=Number(select.value);preset(mode);};
        tileControl.append(select);
        choices.after(tileControl);
    }
    // Start each visible model in motion. Use ?rotate=0 for a static review.
    let auto = new URLSearchParams(location.search).get('rotate') !== '0';
    let visible = false, loop = 0, last = 0, phase = 0;
    const spin = document.createElement('button');
    host.querySelector('.tools').prepend(spin);
    function tick(now) {
        if ((!auto && !field?.playing) || !visible || document.hidden) { loop = 0; return; }
        if (now - last >= (station && mode === 1 ? 95 : 60)) {
            const dt = last ? Math.min((now-last)/1000, .35) : 0;
            last = now;
            if (field?.playing) field.advance(dt);
            if (auto && (vivaldi || line)) {
                phase += dt*.16;
                yaw = (vivaldi ? 1.28 : .43) + .36*Math.sin(phase);
            } else if (auto) {
                yaw += dt*.075;
            }
            draw();
        }
        loop = requestAnimationFrame(tick);
    }
    function syncSpin() {
        cancelAnimationFrame(loop);
        last = 0;
        spin.setAttribute('aria-label',auto ? 'Pause rotation' : 'Rotate model');
        spin.textContent = auto ? 'Pause' : 'Rotate';
        spin.setAttribute('aria-pressed', String(auto));
        if ((auto || field?.playing) && visible && !document.hidden) loop = requestAnimationFrame(tick);
    }
    function stopSpin() {
        if (!auto) return;
        auto = false;
        syncSpin();
        draw();
    }
    spin.onclick = () => {
        if (auto) stopSpin();
        else { auto = true; syncSpin(); }
    };
    canvas.addEventListener('pointerdown', e => { if (e.pointerType === 'touch') stopSpin(); });
    const observer = new IntersectionObserver(entries=>{
        visible = entries[0].isIntersecting;
        syncSpin();
    });
    if (!sections) field = fieldControls(host,key,drive,()=>{
        if (station) selectDrive();
        if (field.overlay) {
            const target = field.fullSphere ? 'sphere' : field.wide ? 'wide' : key;
            if (!surface) returnView = {mode,yaw,tilt,zoom,phase};
            const entering = !surface;
            if (surface?.key !== target) surface = radiationMesh(target);
            if (entering) preset(mode);
            describeSurface();
            panel.querySelector('.drive').textContent = jet ? '30 MHz · full MoM · 1 V blade' : station && field.wide ? '170 MHz · 768 odd ports driven in phase' : drive;
        } else if (surface) {
            surface=null;
            preset(returnView.mode);
            ({yaw,tilt,zoom,phase}=returnView);
        }
        const palette = field.active ? diverging : turbo;
        palette.forEach((rgb,i)=>{
            gradient.fillStyle = 'rgb('+rgb.join(',')+')';
            gradient.fillRect(i,0,1,1);
        });
        if (!jet) panel.querySelector('b').textContent = surface ? 'Relative pattern' : field.active ? 'Instantaneous J' : 'Surface |J|';
        if (!field.active) rescale();
        ticks();
        syncSpin();
        refresh();
    });
    function describeSurface() {
        host.querySelector('.caption').textContent = (field.fullSphere ? 'Full sphere' : 'Upper hemisphere') +
            ' · radius and colour show dB relative to the sampled peak. Grey shows the structure.';
    }
    function selectDrive() {
        if (field.wide && !model.wideJ) {
            const bytes = Uint8Array.from(atob(fieldViews[key].wideMagnitude), c=>c.charCodeAt(0));
            model.wideJ = new Float32Array(bytes.buffer);
            model.widePeak = model.wideJ.reduce((m,x)=>Math.max(m,x),0);
        }
        J = field.wide ? model.wideJ : model.J;
        peak = field.wide ? model.widePeak : model.peak;
        field.use(field.wide ? 'all' : 'amps');
        info = 'Peak '+peak.toPrecision(4)+' A/m · Pause to sample';
        panel.querySelector('.drive').textContent = field.wide ?
            '170 MHz · 1 V on 768 odd ports, even ports at 0 V' : drive;
    }
    if (station) { selectDrive(); rescale(); }
    observer.observe(canvas);
    document.addEventListener('visibilitychange',syncSpin);
    host.stopView = () => {
        observer.disconnect();
        cancelAnimationFrame(loop);
        cancelAnimationFrame(frame);
        document.removeEventListener('visibilitychange',syncSpin);
    };
    syncSpin();
    preset(station || vivaldi || line ? 1 : 0);
}
