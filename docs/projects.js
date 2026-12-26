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
chooser('designs', ['3 × 3 grid', 'Six-site ring'], i => {
    const key = i ? 'ring' : 'grid';
    const dir = '../examples/' + key + '/';
    byId('briefStatus').textContent = '';
    byId('question').textContent = i ? 'How strongly does the opposite site couple?' : 'Does coupling depend on direction?';
    byId('brief').textContent = 'Read AGENTS.md and docs/API.md in the OpenCBFM ZIP. Create a separate project using ' +
        (i ? 'six aligned crossed dipoles on a ring of radius 1 m. Start on +x. Compare adjacent and opposite sites.' :
            'a 3 × 3 grid of crossed dipoles at 0.90 m pitch. Compare the nearest sites on each axis from the centre.') +
        ' At 150 MHz above infinite PEC, plot surface currents for a 1 V drive on port 1 with all other voltages zero. Compare like-polarized mutual impedances and check Z against direct MoM. Deliver MATLAB, data and a PDF with setup, versions and limitations.';
    byId('finding').textContent = i ?
        'For the first polarization, |Z₃₁| is 27.17 Ω at the next site and |Z₇₁| is 2.75 Ω across the ring. Relative matrix error is 0.000105%.' :
        'At equal distance from the centre, first-polarization coupling is 41.81 Ω along x and 35.23 Ω along y. Relative matrix error is 0.00146%.';
    byId('call').textContent = i ? "design_array('ring', 1)" : "design_array('grid', 0.90)";
    byId('report').href = key + '.pdf';
    byId('driver').href = dir + 'run_' + key + '.m';
    byId('mat').href = dir + 'data.mat';
    geometryView(byId('design'), key);
});
