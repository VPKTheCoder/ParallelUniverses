// Progressive enhancement only: the site is fully readable without this file.
(() => {
  "use strict";

  const q = document.getElementById("q");
  const family = document.getElementById("family");
  const probe = document.getElementById("probe");
  const count = document.getElementById("count");
  const rows = Array.from(document.querySelectorAll(".theory-row"));

  if (q && family && probe && count && rows.length) {
    const apply = () => {
      const needle = q.value.trim().toLowerCase();
      const fam = family.value;
      const prb = probe.value;
      let shown = 0;
      for (const row of rows) {
        const matches =
          (!needle || row.textContent.toLowerCase().includes(needle)) &&
          (!fam || row.dataset.family === fam) &&
          (!prb || row.dataset.probe === prb);
        row.hidden = !matches;
        if (matches) shown += 1;
      }
      count.textContent = shown + " shown";
    };
    q.addEventListener("input", apply);
    family.addEventListener("change", apply);
    probe.addEventListener("change", apply);
  }

  const reduce = window.matchMedia("(prefers-reduced-motion: reduce)").matches;
  const targets = document.querySelectorAll(".reveal");
  if (!reduce && "IntersectionObserver" in window && targets.length) {
    const observer = new IntersectionObserver(
      (entries) => {
        for (const entry of entries) {
          if (entry.isIntersecting) {
            entry.target.classList.add("in");
            observer.unobserve(entry.target);
          }
        }
      },
      { rootMargin: "0px 0px -40px 0px" }
    );
    for (const target of targets) observer.observe(target);
  } else {
    for (const target of targets) target.classList.add("in");
  }
})();
