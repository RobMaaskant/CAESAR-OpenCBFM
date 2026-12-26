'use strict';
// Orthographic software renderer. Depth testing keeps overlapping metal surfaces
// visible in the correct order, including on browsers without WebGL.
function geometryView(host, key) {
    const station = key === 'HBA48Tiles';
    const line = key === 'HBA_CBFM';
    const vivaldi = ['CBFMethod', 'MLCBFM', 'PerturbedInfArray'].includes(key);
    const plate = key === 'SquarePlate';
    const slots = key === 'TSA112';
    const {v, t} = meshes[key];
    const views = station ? ['16-element tile', 'Full station', 'One element'] :
        vivaldi ? ['Three-element tile', 'Seven tiles', 'One element'] :
        line ? ['Centre sites', 'All 11 sites', 'One element'] : ['Oblique', 'Top'];
    const notes = station ? [
        'One 5 × 5 m screen with 16 crossed dipoles at 1.25 m pitch. Gold and turquoise distinguish the two polarizations.',
        '48 finite screens, 768 crossed dipoles and 1,536 ports. The first 16 elements form the driven tile. Use + for a closer look.',
        'One crossed dipole and its 1.25 m screen cell. Feed heights are 432.5 and 442.5 mm.'] :
        vivaldi ? ['Three tapered slots on a 125 mm pitch. Only metal above the ground plane is shown. The mouths reach 350 mm above the ground plane.',
        'Seven groups of three elements on 500 mm tile centres. The infinite ground plane is implicit.',
        'Centre element cut from the connected sheet. Zoom to inspect the tapered slot and feed cavity.'] :
        line ? ['Three central sites at 0.8 m pitch, with two feeds at each site.',
        'Eleven sites above an implicit infinite ground plane, with the centre site first in the port ordering.',
        'Crossed dipole at the origin. Feed heights are 447.5 and 457.5 mm.'] :
        [plate ? 'One metre square conducting plate. The lines show the triangular mesh.' :
        '112 interconnected tapered slots. The two orientations share a conducting ground sheet.'];
    host.innerHTML = '<div class="viewButtons"></div><canvas tabindex="0" aria-label="Rotate the antenna geometry with the arrow keys. Use plus and minus to zoom."></canvas>' +
        '<div class="tools"><span>Drag to rotate</span><button aria-label="Zoom out">−</button><button aria-label="Zoom in">+</button><button>Reset</button></div><p class="caption"></p>';
    const canvas = host.querySelector('canvas');
    const ctx = canvas.getContext('2d');
    const choices = host.querySelector('.viewButtons');
    const tools = host.querySelectorAll('.tools button');
    const xyz = new Float32Array(3*v.length);
    let wire = false, current = false;
    let mode = 0, yaw, tilt, zoom, faces, offsets, centre, span, drag, frame;
    function preset(index) {
        mode = index;
        zoom = 1;
        yaw = vivaldi ? 1.28 : line ? 0.43 : -0.65;
        tilt = vivaldi ? 0.20 : station ? 0.48 : 0.53;
        if ((plate || slots) && mode === 1) { yaw = 0; tilt = Math.PI/2; }
        if (station && mode === 1) tilt = 0.66;
        if (station && mode === 2) tilt = 0.32;
        offsets = station ? elements.slice(0,[16,768,1][mode]) : [[0,0]];
        centre = station ? [[2.575,2.575,.21],[0,0,.2],[.7,.7,.24]][mode] :
            slots ? [.53125,.46875,.15] : [0,0,plate ? 0 : line ? .33 : .17];
        span = station ? [7.6,58,1.96][mode] : vivaldi ? [.60,3.55,.59][mode] :
            line ? [2.65,9.25,1.17][mode] : slots ? 1.66 : 1.58;
        faces = [];
        for (const [a,b,c] of t) {
            const x = (v[a][0]+v[b][0]+v[c][0])/3;
            const y = (v[a][1]+v[b][1]+v[c][1])/3;
            const ground = v[a][2] === 0 && v[b][2] === 0 && v[c][2] === 0;
            if (vivaldi && (v[a][2]<0 || v[b][2]<0 || v[c][2]<0)) continue;
            if (vivaldi && Math.abs(y) > [.188,2,.0625][mode]) continue;
            if (line && Math.abs(x) > [1.19,5,.39][mode]) continue;
            let col = 0;
            if (!plate && ground) col = 2;
            else if (vivaldi) col = Math.round(y/.5) % 2 ? 1 : 0;
            else if (slots) col = Math.abs(v[a][0]-v[b][0]) > Math.abs(v[a][1]-v[b][1]) ? 0 : 1;
            else if (!plate) col = Math.abs(y) > .00001 ? 1 : 0;
            faces.push([a*3,b*3,c*3,col]);
        }
        [...choices.children].forEach((el,i) => el.setAttribute('aria-pressed',mode===i));
        host.querySelector('.caption').textContent = notes[mode] || notes[0];
        draw();
    }
    function draw() {
        const w = canvas.width = drag ? 640 : 1320;
        const h = canvas.height = w * 0.69 | 0;
        const image = ctx.createImageData(w,h);
        const pixels = new Uint32Array(image.data.buffer);
        const depth = new Float32Array(w*h).fill(-Infinity);
        const cs = Math.cos(yaw), sn = Math.sin(yaw), ct = Math.cos(tilt), st = Math.sin(tilt);
        const s = w * zoom / span;
        for (let i=0; i<v.length; i++) {
            const x = v[i][0], y = v[i][1], z = v[i][2]-centre[2];
            xyz[3*i] = s * (cs*x+sn*y);
            xyz[3*i+1] = -s * (st*(cs*y-sn*x)+ct*z);
            xyz[3*i+2] = s * (ct*(sn*x-cs*y)+st*z);
        }
        for (let k=0; k<offsets.length; k++) {
            const heat = current ? colour(Math.max(offsets[k][2],offsets[k][3])).match(/\d+/g).map(Number) : null;
            const x=offsets[k][0]-centre[0], y=offsets[k][1]-centre[1];
            const ox=w/2+s*(cs*x+sn*y), oy=h/2-s*st*(cs*y-sn*x), oz=s*ct*(sn*x-cs*y);
            if (station && (ox < -s || ox>w+s || oy< -s || oy>h+s)) continue;
            for (let n=0;n<faces.length;n++) {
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
                const nx=(by-ay)*(cz-az)-(bz-az)*(cy-ay);
                const ny=(bz-az)*(cx-ax)-(bx-ax)*(cz-az);
                let light=.64+.36*Math.abs((-.38*nx-.58*ny+.72*det)/Math.sqrt(nx*nx+ny*ny+det*det));
                const screen=f[3]===2;
                const rgb = screen && current ? heat : screen ? (station && mode===1 && k<16 ? [89,138,178] : [42,91,125]) :
                    f[3]===1 || plate ? [68,240,222] : [255,187,78];
                if (current && screen) light = 1;
                const mesh = wire || plate || (screen && !slots && mode===2);
                for (let j=top;j<=bottom;j++) {
                    let u=du*(left-ax)+(ax-cx)*(j-ay)/det;
                    let q=dv*(left-ax)+(bx-ax)*(j-ay)/det;
                    for (let i=left;i<=right;i++,u+=du,q+=dv) {
                        if (u<-.00001 || q<-.00001 || u+q>1.00001) continue;
                        const at=j*w+i, z=az+u*(bz-az)+q*(cz-az);
                        if (z<depth[at]) continue;
                        depth[at]=z;
                        let shade=light;
                        if(mesh && Math.min(u,q,1-u-q)<.027) shade*=.48;
                        if(screen && station) {
                            const edge=Math.max(Math.abs(v[a/3][0]+u*(v[b/3][0]-v[a/3][0])+q*(v[c/3][0]-v[a/3][0])),
                                Math.abs(v[a/3][1]+u*(v[b/3][1]-v[a/3][1])+q*(v[c/3][1]-v[a/3][1])));
                            if(edge>.625-Math.min(.025,1.6/s)) shade*=.45;
                        }
                        pixels[at]=0xff000000 | (rgb[2]*shade<<16) | (rgb[1]*shade<<8) | (rgb[0]*shade|0);
                    }
                }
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
        tilt=Math.max(.035,Math.min(Math.PI/2,tilt+dy));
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
        if(!drag) return;
        rotate((e.clientX-drag[0])*.009,(e.clientY-drag[1])*.007);
        drag=[e.clientX,e.clientY];
    };
    canvas.onlostpointercapture=()=>{drag=null;refresh();};
    canvas.onkeydown=e=>{
        const arrows={ArrowLeft:[-.12,0],ArrowRight:[.12,0],ArrowUp:[0,.12],ArrowDown:[0,-.12]};
        if(arrows[e.key]) rotate(...arrows[e.key]);
        else if(['+','=','-'].includes(e.key)) magnify(e.key==='-'?.8:1.25);
        else return;
        e.preventDefault();
    };
    tools[0].onclick=()=>magnify(.8);
    tools[1].onclick=()=>magnify(1.25);
    tools[2].onclick=()=>preset(mode);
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
    if (!plate) toggle('Mesh', on => { wire = on; });
    if (station) {
        const legend = document.createElement('div');
        legend.hidden = true;
        legend.innerHTML = '<div class="legend"><span>−80</span><i></i><span>0 dB</span></div><p class="caption">Screen colour encodes the larger feed current per site relative to the station peak. It does not show ground surface current.</p>';
        host.append(legend);
        toggle('Port levels', on => { current = on; legend.hidden = !on; });
    }
    preset(0);
}
