// Fills the numbers of the database (<... data-stat="reactions">) on the Home, Tutorial and About pages from
// data/featbio-data.js, after the page has loaded. Replacing the data file updates them too.
(() => {
  const els = [...document.querySelectorAll("[data-stat]")];
  if (!els.length) return;
  const fill = () => {
    const A = window.FEATBIO_DATA && window.FEATBIO_DATA.atlas; if (!A) return;
    const n = v => v.toLocaleString("en-US");
    const S = { reactions: n(A.rxns.length), metabolites: n(A.mets.length), genes: n(A.genes.length), maps: n(A.pathways.length),
                subsystems: n(A.meta.subsystems.length), version: "v" + A.meta.version };
    for (const e of els) e.textContent = S[e.dataset.stat] ?? "—";
  };
  const load = () => { const s = document.createElement("script"); s.src = "data/featbio-data.js"; s.onload = fill; document.body.appendChild(s); };
  if (document.readyState === "complete") load(); else addEventListener("load", load);
})();
