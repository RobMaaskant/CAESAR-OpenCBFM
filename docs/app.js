'use strict';
const byId = id => document.getElementById(id);
geometryView(byId('station'), 'HBA48Tiles');

const cases = [
    ['TSA112', 'Slot array', 'Where does the power go?', 16,
     'Drive slot 29 in the 112-port array at 1 GHz. Find the strongest coupled neighbour in each polarization. Repeat for an edge port and report the change in accepted power. Label the reference plane on every plot.',
     'Port 29 accepts 4.912 mW. The recorded radiation integral differs by 0.00374%. The feeds are voltage gaps. Connector measurements require an additional feed model.',
     ['coupling']],
    ['HBA_CBFM', 'Dipole line', 'Does an edge element see the same impedance?', 9,
     'Compare the centre and edge feeds of the 11-site dual-polarized line at 150 MHz. Repeat with seven sites. Check the smaller impedance matrix against direct MoM and plot the largest entrywise deviation.',
     'For seven sites, the relative Frobenius difference from direct MoM is 0.0176%. The largest entrywise difference is 0.0477 Ω.',
     ['patterns', 'Z']],
    ['MLCBFM', 'Two levels', 'How much detail survives compression?', 12,
     'Reduce the seven Vivaldi tiles in two stages. Plot field error versus angle for each polarization and identify the worst excitation. Explain how field error differs from impedance error.',
     'The second level retains 532 of 875 directions. Against direct MoM, the relative matrix error is 0.000435% and the sampled field error is 0.00466%.',
     ['Z', 'patterns']],
    ['CBFMethod', 'Vivaldi tiles', 'Which ports couple across tiles?', 11,
     'Reproduce the 21-port single-level Vivaldi model. Plot coupling versus physical separation. Then enrich the basis and compare the impedance and field errors with direct MoM.',
     'The 105-mode case differs from full MoM by 0.456% in impedance and 4.20% in the sampled field. These observables respond differently to truncation.',
     ['patterns', 'Z']],
    ['SquarePlate', 'Square plate', 'How do the centre cuts change with mesh size?', 8,
     'Illuminate the plate at 300 MHz. Compare the reduced current with full MoM along both centre cuts. Repeat after refining the mesh and label the error norms.',
     'With 44 modes on each mesh, halving the spacing from 50 to 25 mm lowers the relative error in the paired centre traces from 1.83% to 1.54%. The coefficient error falls from 1.82% to 1.40%. Each comparison uses direct MoM on the same mesh.',
     ['cuts', 'CBFM_current', 'MoM_current']],
    ['PerturbedInfArray', 'Finite images', 'How many neighbours are enough?', 13,
     'Reproduce broadside excitation with the finite image set. Add one ring of neighbours, then compare the active impedance with the seven-tile calculation. Document the truncation.',
     'The stored three-port result differs by 1.175% from the repeated excitation of seven tiles. The image set is finite.',
     ['Z']],
    ['HBA48Tiles', 'Radio telescope', 'Can a passive model still change?', 14,
     'Use the five saved basis sizes at 170 MHz. Compare accepted power, port currents and impedance. Identify which quantity changes most. Explain what passivity can establish before proposing a larger run.',
     'At 10,752 modes the largest scattering singular value is 0.90628 at 50 Ω. The matrix differs by 4.74% from the largest basis on this mesh. Passivity alone cannot establish convergence.',
     ['Z']]
];
const labels = {patterns:'Patterns', Z:'Impedance', coupling:'Coupling',
    cuts:'Centre cuts', CBFM_current:'Reduced', MoM_current:'Full MoM'};
function chooser(id, names, select) {
    const group = byId(id);
    group.replaceChildren();
    names.forEach((name, i) => {
        const button = document.createElement('button');
        button.textContent = name;
        button.onclick = event => {
            for (const other of group.children) other.setAttribute('aria-pressed', other === button);
            select(i);
            if (event.isTrusted && (id === 'designs' || id === 'choices')) {
                countOpenCBFM('study', id === 'designs' ? byId('report').href.split('/').pop().split('.')[0] : byId('case').textContent);
            }
        };
        group.append(button);
    });
    group.firstChild.click();
}
chooser('choices', cases.map(c => c[1]), i => {
    const [key, name, title, page, prompt, result, plots] = cases[i];
    byId('case').textContent = key;
    byId('credit').textContent = key === 'SquarePlate' ? '' :
        'Credits: ASTRON, ' + (key.startsWith('HBA') ? 'LOFAR project' : 'EMBRACE project');
    const run = document.querySelector('[data-project="' + key + '"]');
    byId('caseTime').textContent = 'Baseline  ·  ' + run.cells[1].textContent + '  ·  See timings ↓';
    byId('title').textContent = title;
    byId('prompt').textContent = prompt;
    byId('info').textContent = '';
    byId('result').textContent = result;
    byId('command').textContent = key === 'HBA_CBFM' ? '[Z, folder] = first_array(7);' : "folder = run_cbfm('" + key + "', true);";
    byId('guide').href = key === 'SquarePlate' ? 'plate.pdf' : 'OpenCBFM-EM-Guide.pdf#page=' + page;
    chooser('plots', ['3D currents', ...plots.map(p => labels[p])], index => {
        const model = byId('model');
        model.stopView?.();
        model.hidden = index !== 0;
        byId('zoom').hidden = index === 0;
        document.querySelector('#lab .note').hidden = index === 0;
        if (index === 0) {
            geometryView(model, key);
            return;
        }
        const j = index - 1;
        const src = plots[j] === 'cuts' ? 'plate-cuts.png' : '../validation/plots/' + key + '_' + plots[j] + '.png';
        byId('plot').alt = name + ' · ' + labels[plots[j]];
        byId('plot').src = byId('zoom').href = src;
    });
});
byId('copy').onclick = async () => {
    const text = 'Read AGENTS.md and START_HERE.md. ' + byId('prompt').textContent +
        ' Preserve the reference files. Deliver runnable MATLAB, a PDF with geometry, setup and validation, and record the actual model, software versions and limitations. Ask before expensive solves.';
    try {
        await navigator.clipboard.writeText(text);
        byId('info').textContent = 'Copied';
        countOpenCBFM('copy', byId('case').textContent);
    } catch {
        window.prompt('Copy the complete prompt', text);
    }
};
