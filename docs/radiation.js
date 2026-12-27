// Sampled angular surface. Use the same orthographic projection and depth
// buffer as the structure. Radius encodes relative dB, not distance in metres.
function radiationMesh(key) {
    const [rows, cols, packed] = radiationSurfaces[key];
    const floor = key==='wide' ? 42 : (key==='aircraft'||key==='sphere') ? 12 : key==='TSA112' ? 15 : 32;
    const db = Uint8Array.from(atob(packed), c=>c.charCodeAt(0));
    const points = new Float32Array(db.length*4);
    const screen = new Float32Array(db.length*4);
    for(let i=0;i<db.length;i++) {
        const a = Math.PI*(key==='sphere'?1:.5)*Math.floor(i/cols)/rows, b = 2*Math.PI*(i%cols)/cols;
        const r = Math.max(0,1-db[i]/(4*floor));
        points[4*i]=r*Math.sin(a)*Math.cos(b);
        points[4*i+1]=r*Math.sin(a)*Math.sin(b);
        points[4*i+2]=r*Math.cos(a);
        points[4*i+3]=r*255;
    }
    function render(pixels,depth,w,h,cx,cy,cz,scale,cs,sn,ct,st) {
        const p=screen;
        for(let i=0;i<p.length;i+=4) {
            const x=points[i], y=points[i+1], z=points[i+2];
            const side=cs*y-sn*x;
            p[i]=cx+scale*(cs*x+sn*y);
            p[i+1]=cy-scale*(st*side+ct*z);
            p[i+2]=cz+scale*(st*z-ct*side);
            p[i+3]=points[i+3];
        }
        function face(a,b,c) {
            const ax=p[a], ay=p[a+1], az=p[a+2], val=p[a+3];
            const bx=p[b]-ax, by=p[b+1]-ay, bz=p[b+2]-az;
            const dx=p[c]-ax, dy=p[c+1]-ay, dz=p[c+2]-az;
            const det=bx*dy-by*dx;
            if (Math.abs(det)<.01) return;
            const left=Math.max(0,Math.ceil(ax+Math.min(0,bx,dx)));
            const right=Math.min(w-1,Math.floor(ax+Math.max(0,bx,dx)));
            const top=Math.max(0,Math.ceil(ay+Math.min(0,by,dy)));
            const bottom=Math.min(h-1,Math.floor(ay+Math.max(0,by,dy)));
            const nx=by*dz-bz*dy, ny=bz*dx-bx*dz;
            const light=.64+.36*Math.abs((det*.85-ny*.44-nx*.28)/Math.hypot(det,nx,ny));
            const db=p[b+3]-val, dc=p[c+3]-val;
            for(let y=top;y<=bottom;y++){
                let u=((left-ax)*dy-(y-ay)*dx)/det;
                let v=((y-ay)*bx-(left-ax)*by)/det;
                for(let x=left;x<=right;x++,u+=dy/det,v-=by/det){
                    if (u<-.00001||v<-.00001||u+v>1.00001) continue;
                    const k=y*w+x,z=az+u*bz+v*dz;
                    if(z<depth[k]) continue;
                    depth[k]=z;
                    const rgb=turbo[Math.min(255,Math.max(0,Math.round(val+u*db+v*dc)))];
                    pixels[k]=0xff000000|(rgb[2]*light<<16)|(rgb[1]*light<<8)|(rgb[0]*light|0);
                }
            }
        }
        for(let i=0;i<rows*cols;i++){
            const a=i*4, b=(i%cols===cols-1?i+1-cols:i+1)*4;
            face(a,a+cols*4,b+cols*4);
            face(a,b+cols*4,b);
        }
    }
    return {render,floor,key};
}
