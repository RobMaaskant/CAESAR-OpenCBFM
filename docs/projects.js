function copyBrief(button, source, status) {
    byId(button).onclick = async () => {
        const text = byId(source).textContent;
        try {
            await navigator.clipboard.writeText(text);
            byId(status).textContent = ' Copied';
            countOpenCBFM('copy', button === 'copyStart' ? 'starter' : byId('report').href.split('/').pop().split('.')[0]);
        } catch {
            window.prompt('Copy the complete prompt', text);
        }
    };
}
copyBrief('copyStart', 'starter', 'startStatus');
copyBrief('copyBrief', 'brief', 'briefStatus');
chooser('designs', ['737 airframe', '289 loops', '253 director stacks', '3 × 3 grid', 'Irregular ring'], index => {
    byId('jetImage').hidden = byId('jetSwitch').hidden = index !== 0;
    byId('report').textContent = index === 0 ? 'Basis study PDF ↗' : 'PDF report ↗';
    byId('mat').textContent = index === 0 ? 'Mesh generator ↗' : 'Matrices ↓';
    if (index === 0) {
        const path = '../examples/aircraft/';
        byId('report').href = 'aircraft.pdf';
        byId('driver').href = path + 'run_aircraft_adaptive.m';
        byId('mat').href = path + 'aircraft_refined.m';
        byId('briefStatus').textContent = '';
        byId('designCredit').hidden = true;
        byId('question').textContent = 'How does a blade antenna excite an airframe?';
        byId('brief').textContent = 'Read AGENTS.md. Model a 737-800 inspired PEC airframe at 30 MHz with a 1.2 m dorsal blade. Triangulate curved surfaces and split them into connected sections of about 1,200 triangles. Train local bases with neighbouring currents and apply ACA to distant blocks. Check full MoM on the same mesh, including feed impedance, seam currents, residual and conditioning. Screen for interior resonances.';
        byId('finding').textContent = 'The curved model has 29,024 current unknowns across 17 connected sections. Select View curved sections and zoom into the antenna or engine to inspect the connections.';
        byId('checks').textContent = 'At 30 MHz, iterative CBFM + ACA reduced 29,024 unknowns to 6,882. Build and solve took 29 min 10 s versus 87 min for full MoM on this computer. Relative differences were 0.137% in surface current (area weighted) and 1.25 ppm in feed impedance.';
        byId('call').textContent = "addpath('examples/aircraft'); run_aircraft()  % small test first";
        let showCurrent = true;
        function switchView() {
            geometryView(byId('design'), showCurrent ? 'aircraft' : 'airframe');
            byId('jetSwitch').textContent = showCurrent ? 'View curved sections' : 'View surface currents';
        }
        byId('jetSwitch').onclick = () => { showCurrent = !showCurrent; switchView(); };
        switchView();
        return;
    }
    index--;
    const key = ['loops', 'directors', 'grid', 'ring'][index];
    const dir = '../examples/' + key + '/';
    byId('briefStatus').textContent = '';
    byId('report').href = key + '.pdf';
    byId('driver').href = dir + 'run_' + key + '.m';
    byId('mat').href = dir + 'data.mat';
    byId('designCredit').hidden = index < 2;
    geometryView(byId('design'), key);
    if (index < 2) {
        const loops = index === 0;
        const data = meshes[key].info;
        byId('question').textContent = loops ? 'How does the current spread across 289 loops?' : 'What do the passive directors carry?';
        byId('brief').textContent = 'Read AGENTS.md and docs/API.md. Build ' +
            (loops ? 'a 17 × 17 array of rectangular PEC loops on a 1.50 m lattice. Start with 3 × 3 loops.' :
                'a circular array of 253 driven PEC strips on a 1.05 m lattice with two shorter directors above each feed. Start with a five-site cross.') +
            ' Use 150 MHz, infinite PEC ground and a Gaussian voltage taper. Require less than 0.1% relative error in Z against direct MoM on the small array before scaling up. Check full-array passivity and reciprocity. Deliver MATLAB, data, surface currents and a validation PDF.';
        byId('finding').textContent = (loops ? '9 loops' : '5 sites') + ' vs direct MoM · ' +
            (100*data.error).toPrecision(3) + '% relative error in Z. Largest entry difference ' +
            data.maxOhm.toPrecision(3) + ' Ω.';
        byId('checks').textContent = 'Full array · ' + data.rwg.toLocaleString('en-US') + ' current unknowns reduced to ' +
            data.modes.toLocaleString('en-US') + ' modes. Minimum resistance eigenvalue ' + data.minimumOhm.toPrecision(4) +
            ' Ω. Relative reciprocity difference ' + data.reciprocity.toExponential(2) + '.';
        byId('call').textContent = loops ? "design_aperture('loops', 8)" : "design_aperture('directors', 9)";
        return;
    }
    byId('checks').textContent = 'Direct MoM covers this entire layout on the same mesh.';
    const i = index - 2;
    byId('question').textContent = i ? 'What does breaking symmetry cost?' : 'Does coupling depend on direction?';
    byId('brief').textContent = 'Read AGENTS.md and docs/API.md in the OpenCBFM ZIP. Create a separate project using ' +
        (i ? 'six aligned crossed dipoles at azimuths 0°, 54°, 125°, 181°, 237° and 306° on a ring of radius 1 m. Time this and the regular ring. Compare coupling to sites 2 and 4.' :
            'a 3 × 3 grid of crossed dipoles at 0.90 m pitch. Compare the nearest sites on each axis from the centre.') +
        ' At 150 MHz above infinite PEC, plot surface currents for a 1 V drive on port 1 with all other voltages zero. Compare like-polarized mutual impedances and check Z against direct MoM. Deliver MATLAB, data and a PDF with setup, versions and limitations.';
    byId('finding').textContent = i ?
        'Moving site 2 from 60° to 54° increases |Z₃₁| from 27.17 to 31.69 Ω. The irregular array needs 16 interaction blocks instead of 10. Its full matrix differs from direct MoM by 0.0000392%.' :
        'At equal distance from the centre, first-polarization coupling is 41.81 Ω along x and 35.23 Ω along y. Relative matrix error is 0.00146%.';
    byId('call').textContent = i ? "design_array('irregular', 1)" : "design_array('grid', 0.90)";
});
