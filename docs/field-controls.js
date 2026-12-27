// Projection of complex centroid currents onto a fixed Cartesian axis.
function fieldControls(host, key, drive, onChange) {
    const data = fieldViews[key];
    const station = key === 'HBA48Tiles', plate = key === 'SquarePlate';
    const bar = document.createElement('div');
    bar.className = 'fieldBar';
    bar.innerHTML = '<div class="fieldTabs"><button>Magnitude</button><button>Animate J</button><button>' +
        (plate ? '2D RCS' : '2D cuts') + '</button><button>' + (plate ? '3D RCS' : '3D pattern') + '</button></div>' +
        '<div class="phaseRow" hidden><button>Freeze</button><select aria-label="Current component">' +
        '<option>Jx</option><option>Jy</option><option>Jz</option></select>' +
        '<input type="range" min="0" max="360" value="0" aria-label="Electrical phase"><output>0°</output></div>';
    host.classList.remove("overlayMode","showBeam");
    host.prepend(bar);
    const chart = document.createElement('div');
    chart.className = 'beamChart';
    chart.hidden = true;
    chart.innerHTML = (station ? '<select aria-label="Station excitation"><option>48 tiles · broadside</option><option>First tile only</option></select>' : '') +
        '<canvas width="1120" height="760" role="img"></canvas><p></p><input type="range" min="0" max="360" value="180" aria-label="Cut angle"><small></small>';
    bar.after(chart);
    const [mag, animate, beam, overlay, freeze] = bar.querySelectorAll('button');
    const slider = bar.querySelector('input'), axis = bar.querySelector('select');
    const phaseText = bar.querySelector('output');
    const state = {active:false, playing:false, angle:0, axis:data.axis};
    state.fullSphere = key==='aircraft';
    if (state.fullSphere) {
        const extent=document.createElement('label');
        extent.className='extent';
        extent.innerHTML='<select aria-label="Pattern coverage"><option>Full sphere</option><option>Upper hemisphere</option></select>';
        bar.append(extent);
        extent.querySelector('select').onchange=e=>{
            state.fullSphere=e.target.selectedIndex===0;
            onChange();
        };
    }
    state.radius=1;
    const size=document.createElement('label');
    size.className='patternSize';
    size.innerHTML='Pattern size <input aria-label="Pattern size" type="range" min="45" max="120" value="100">';
    bar.append(size);
    size.querySelector('input').oninput=e=>{
        state.radius=Number(e.target.value)/100;
        onChange();
    };
    axis.selectedIndex = state.axis;
    const cache = {};
    let solution = 'amps';
    state.use = name => {
        solution = name;
        if (!state.active) return;
        if (!cache[name]) cache[name] = new Int8Array(Uint8Array.from(atob(data[name]), c=>c.charCodeAt(0)).buffer);
        state.vector = cache[name];
    };
    state.advance = dt => {
        if (dt) state.angle = (state.angle + 45*dt) % 360;
        slider.value = Math.round(state.angle);
        phaseText.value = slider.value+'°';
    };
    function play(value) {
        state.playing = value;
        freeze.textContent = value ? 'Freeze' : 'Play';
        onChange();
    }
    let currentDrive=1, patternDrive=0;
    function choose(button) {
        state.overlay = button===overlay;
        state.pattern = state.overlay || button===beam;
        if (source) {
            source.selectedIndex = state.pattern ? patternDrive : currentDrive;
            state.wide = source.selectedIndex===0;
        }
        host.classList.toggle('overlayMode',state.overlay);
        state.active = button === animate;
        for (const b of [mag,animate,beam,overlay]) b.setAttribute('aria-pressed',String(b===button));
        host.classList.toggle('showBeam',button===beam);
        chart.hidden = button!==beam;
        bar.querySelector('.phaseRow').hidden = !state.active;
        state.use(solution);
        if (!chart.hidden) plot();
        play(state.active);
    }
    mag.setAttribute('aria-pressed','true');
    for (const b of [mag,animate,beam,overlay]) b.onclick=()=>choose(b);
    freeze.onclick=()=>play(!state.playing);
    slider.oninput=()=>{state.angle=Number(slider.value);state.advance(0);play(false);};
    axis.onchange=()=>{state.axis=axis.selectedIndex;onChange();};

    const pointer = chart.querySelector('input'), source = chart.querySelector('select');
    const canvas = chart.querySelector('canvas'), ctx = canvas.getContext('2d');
    const colors = ['#6df2d4','#ffbf67'];
    function plot() {
        const wide = station && source.selectedIndex===0;
        const series = wide ? data.wide : data.cuts;
        const i = Number(pointer.value), angle = i/2-90;
        const unit = plate ? 'dBsm' : 'dB';
        const top = plate ? 20 : 0, bottom = top-60;
        const x = n=>94+952*n/360, y = db=>132+500*(top-Math.max(bottom,db))/60;
        ctx.clearRect(0,0,1120,760);
        function label(text,a,b,color='#c1d5e6',align='center',size=28) {
            ctx.fillStyle=color;ctx.font='600 '+size+'px Segoe UI, sans-serif';ctx.textAlign=align;ctx.fillText(text,a,b);
        }
        label(plate?'Bistatic RCS  /  dBsm':'Relative field  /  dB',94,65,'#f3faff','left',35);
        label('XZ',835,65,colors[0],'center',34);label('YZ',977,65,colors[1],'center',34);
        ctx.strokeStyle='#35536a';ctx.lineWidth=2;
        for(let db=bottom;db<=top;db+=10) {
            ctx.fillStyle='#35536a';ctx.fillRect(94,y(db),952,2);label(String(db),77,y(db)+9,'#bcd3de','right');
        }
        for(let n=0;n<=360;n+=60) {
            ctx.fillStyle='#35536a';ctx.fillRect(x(n),132,2,500);label((n/2-90)+'°',x(n),678);
        }
        label('Angle from +z',570,735);
        series.forEach((s,j)=>{
            ctx.strokeStyle=colors[j];ctx.lineWidth=5;ctx.beginPath();
            s.forEach((a,n)=>ctx.lineTo(x(n),y(a)));
            ctx.stroke();
        });
        ctx.fillStyle='#fff9';ctx.fillRect(x(i)-1,118,3,524);
        series.forEach((s,j)=>{
            ctx.fillStyle=colors[j];ctx.beginPath();ctx.arc(x(i),y(s[i]),j?8:13,0,2*Math.PI);ctx.fill();
        });
        const fmt = n=>n<=-140?'≤ −140':n.toFixed(2);
        chart.querySelector('p').textContent=angle+'°   ·   XZ '+fmt(series[0][i])+' '+unit+'   ·   YZ '+fmt(series[1][i])+' '+unit;
        canvas.setAttribute('aria-label',chart.querySelector('p').textContent);
        chart.querySelector('small').textContent=(plate?'300 MHz · normal incidence · 1 V/m, x-polarized. ':
            (wide?'170 MHz · 1 V on 768 odd ports, even ports at 0 V':key==='aircraft'?'30 MHz · full MoM · 1 V blade':key==='PerturbedInfArray'?'1 GHz · seven repeated tiles, in phase':drive)+'. Peak across both cuts = 0 dB. ') +
            'Centroid approximation · 0.5° steps · positive angles toward +x or +y.';
    }
    pointer.oninput=plot;
    if (source) {
        const label=document.createElement('label');
        label.textContent='Drive ';
        label.append(source);
        bar.querySelector('.fieldTabs').after(label);
        source.selectedIndex = currentDrive;
        state.wide = source.selectedIndex===0;
        source.onchange=()=>{
            if (state.pattern) patternDrive=source.selectedIndex;
            else currentDrive=source.selectedIndex;
            state.wide = source.selectedIndex===0;
            if (!chart.hidden) plot();
            onChange();
        };
    }
    function probe(e) {
        const r=canvas.getBoundingClientRect();
        pointer.value=Math.round(((e.clientX-r.left)*1120/r.width-94)*360/952);
        plot();
    }
    canvas.onpointermove=probe;canvas.onpointerdown=probe;
    return state;
}
