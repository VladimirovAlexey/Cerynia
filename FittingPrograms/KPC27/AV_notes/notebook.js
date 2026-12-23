// Build the table of contents from h2/h3 headings and run entries.
(function buildTOC() {
  const list = document.getElementById('toc-list');
  const items = document.querySelectorAll('main h2, main h3, main details.stage, main details.section, main details.run, main details.notes-block, main details.logday');
  let n = 0;
  items.forEach(el => {
    if (!el.id) el.id = 'sec-' + (++n);
    let text, cls;
    if (el.tagName === 'DETAILS') {
      const s = el.querySelector(':scope > summary').cloneNode(true);
      s.querySelectorAll('.badge, .date').forEach(x => x.remove());
      text = s.textContent.trim();
      cls = el.classList.contains('stage') || el.classList.contains('logday') ? 'stage'
          : el.classList.contains('notes-block') ? 'lvl3'
          : el.classList.contains('section') ? 'run'
          : el.closest('details.section') ? 'sub' : 'run';
    } else {
      text = el.textContent.trim(); cls = el.tagName === 'H2' ? 'lvl2' : 'lvl3';
    }
    const li = document.createElement('li'); li.className = cls;
    const a = document.createElement('a'); a.href = '#' + el.id; a.textContent = text;
    li.appendChild(a); list.appendChild(li);
  });
})();

// Expand / collapse every block.
function setAll(open) { document.querySelectorAll('details').forEach(d => d.open = open); }

// Following an internal link opens the target (and the blocks around it).
function reveal(id) {
  const el = document.getElementById(id);
  if (!el) return;
  for (let p = el; p; p = p.parentElement) if (p.tagName === 'DETAILS') p.open = true;
  el.scrollIntoView({ behavior: 'smooth', block: 'start' });
  el.classList.add('flash'); setTimeout(() => el.classList.remove('flash'), 1200);
}
document.addEventListener('click', e => {
  const a = e.target.closest('a[href^="#"]');
  if (!a) return;
  const id = decodeURIComponent(a.getAttribute('href').slice(1));
  if (document.getElementById(id)) { e.preventDefault(); history.replaceState(null, '', '#' + id); reveal(id); }
});
// MathJax \eqref links are also handled by the listener above.
window.addEventListener('load', () => { if (location.hash) reveal(decodeURIComponent(location.hash.slice(1))); });
