'use strict';
// Send only predefined event labels from the published site.
function countOpenCBFM(kind, item) {
    if (location.origin !== 'https://robmaaskant.github.io' ||
        location.pathname !== '/CAESAR-OpenCBFM/' && location.pathname !== '/CAESAR-OpenCBFM/index.html') return;
    fetch('https://caesar-openmom-impact.pages.dev/e/opencbfm', {
        method: 'POST', mode: 'no-cors', credentials: 'omit', referrerPolicy: 'no-referrer',
        keepalive: true, body: kind + ':' + item
    }).catch(() => {});
}
countOpenCBFM('visit', 'home');
document.addEventListener('click', event => {
    const anchor = event.target.closest('a[href]');
    if (!anchor) return;
    const file = new URL(anchor.href).pathname.split('/').pop();
    if (file === 'CAESAR-OpenCBFM-0.1.0.zip') countOpenCBFM('zip', 'release');
    const pdf = file.replace(/\.pdf$/i, '');
    if (pdf !== file && /^[a-zA-Z0-9-]+$/.test(pdf)) countOpenCBFM('pdf', pdf);
});
