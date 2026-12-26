function copyBrief(button, source, status) {
    byId(button).onclick = async () => {
        const text = byId(source).textContent;
        try {
            await navigator.clipboard.writeText(text);
            byId(status).textContent = ' Copied';
        } catch {
            window.prompt('Copy the complete prompt', text);
        }
    };
}
copyBrief('copyStart', 'starter', 'startStatus');
copyBrief('copyBrief', 'brief', 'briefStatus');
chooser('designs', ['289 loops', '253 director stacks', '3 × 3 grid', 'Six-site ring'], index => {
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
    byId('question').textContent = i ? 'How strongly does the opposite site couple?' : 'Does coupling depend on direction?';
    byId('brief').textContent = 'Read AGENTS.md and docs/API.md in the OpenCBFM ZIP. Create a separate project using ' +
        (i ? 'six aligned crossed dipoles on a ring of radius 1 m. Start on +x. Compare adjacent and opposite sites.' :
            'a 3 × 3 grid of crossed dipoles at 0.90 m pitch. Compare the nearest sites on each axis from the centre.') +
        ' At 150 MHz above infinite PEC, plot surface currents for a 1 V drive on port 1 with all other voltages zero. Compare like-polarized mutual impedances and check Z against direct MoM. Deliver MATLAB, data and a PDF with setup, versions and limitations.';
    byId('finding').textContent = i ?
        'For the first polarization, |Z₃₁| is 27.17 Ω at the next site and |Z₇₁| is 2.75 Ω across the ring. Relative matrix error is 0.000105%.' :
        'At equal distance from the centre, first-polarization coupling is 41.81 Ω along x and 35.23 Ω along y. Relative matrix error is 0.00146%.';
    byId('call').textContent = i ? "design_array('ring', 1)" : "design_array('grid', 0.90)";
});
