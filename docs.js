(() => {
  "use strict";
  const byId = id => document.getElementById(id);
  const side = document.querySelector(".side");
  const menu = byId("contents-toggle");
  const pages = [...document.querySelectorAll("#chapters a")];
  const sections = [...document.querySelectorAll("#sections a")];
  const targets = sections.map(link => byId(link.hash.slice(1)));

  function expand(open) {
    menu.setAttribute("aria-expanded", String(open));
    side.classList.toggle("expanded", open);
  }
  menu.onclick = () => expand(!side.classList.contains("expanded"));
  document.addEventListener("click", e => {
    if (!menu.contains(e.target)) expand(false);
  });
  let active = -1;
  function track() {
    if (!targets.length) return;
    let index = targets.findLastIndex(section => section.getBoundingClientRect().top <= 145);
    if (scrollY + innerHeight >= document.documentElement.scrollHeight - 4) index = targets.length - 1;
    if (active === index) return;
    sections[active]?.removeAttribute("aria-current");
    active = index;
    if (active < 0) {
      side.scrollTop = 0;
      return;
    }
    const selected = sections[index];
    selected.setAttribute("aria-current", "location");
    if (menu.offsetWidth) return;
    const { top, bottom } = selected.getBoundingClientRect();
    const box = side.getBoundingClientRect();
    if (bottom > box.bottom) side.scrollTop += bottom - box.bottom + 16;
    else if (top < box.top) side.scrollTop -= box.top - top + 16;
  }
  window.addEventListener("scroll", track, {passive:true});
  window.addEventListener("load", track);
  window.addEventListener("resize", track);

  // Index published headings and table rows on first use. Search needs no separate service.
  const dialog = byId("search-dialog");
  const query = byId("query");
  const results = byId("matches");
  const count = byId("match-count");
  const normal = text => text.normalize("NFKD").toLowerCase()
    .replace(/[\u0300-\u036f]/g, "").replace(/[^a-z0-9]+/g," ").trim();
  const words = el => el.textContent.replace(/\s+/g, " ").trim();
  function indexPage(doc, page) {
    const entries = [];
    const chapter = words(doc.querySelector("h1"));
    function add(id, heading, description, context, prefix = "") {
      const title = normal(heading);
      const path = normal(prefix + " " + heading);
      const haystack = [title, path, normal(context), normal(description), normal(chapter)].join(" ");
      entries.push({url: page + "#" + id, heading, description, context, chapter, title, path, haystack});
    }
    for (const section of doc.querySelectorAll("article > section")) {
      const root = words(section.querySelector("h1,h2"));
      let sub = "";
      let pending = null;
      for (const el of section.children) {
        if (/^H[1-3]$/.test(el.tagName)) {
          if (el.tagName === "H3") sub = words(el);
          pending = {id: el.id || section.id, label:sub || root};
          add(pending.id, pending.label, "", sub ? root : "", section.id);
          pending.index = entries.length - 1;
        } else if (el.tagName === "TABLE") {
          for (const row of el.querySelectorAll("tbody tr[id]")) {
            const [key, type, meaning] = [...row.cells].map(words);
            add(row.id, key, [type, meaning].join(" · "), [root, sub].filter(Boolean).join(" / "), section.id);
            const entry = entries.at(-1);
            entry.haystack += " " + normal(row.id);
            if (chapter === "TOML parameters" && sub) {
              entry.haystack += " " + normal(section.id + " " + sub + " " + key);
            }
          }
        } else if (pending && el.matches("p, ol, ul, aside, details, dl, .command")) {
          const entry = entries[pending.index];
          const extra = words(el);
          entry.haystack += " " + normal(extra);
          if (!entry.description) entry.description = extra;
        }
      }
    }
    return entries;
  }
  let entries = [], loading = false, partial = false;
  async function loadDocs() {
    if (loading || (entries.length && !partial)) return;
    loading = true;
    partial = false;
    const all = await Promise.all(pages.map(async link => {
      const page = link.href;
      try {
        if (link.hasAttribute("aria-current")) return indexPage(document, page);
        const response = await fetch(link.href);
        if (!response.ok) throw new Error("Unavailable chapter");
        const doc = new DOMParser().parseFromString(await response.text(),"text/html");
        return indexPage(doc, page);
      } catch {
        partial = true;
        return [];
      }
    }));
    entries = all.flat();
    loading = false;
    if (dialog.open) render();
  }
  let selected = -1;
  function select(index) {
    const options = results.children;
    options[selected]?.removeAttribute("aria-selected");
    selected = index;
    const option = options[index];
    if (!option) return query.removeAttribute("aria-activedescendant");
    option.setAttribute("aria-selected", "true");
    query.setAttribute("aria-activedescendant",option.id);
    option.scrollIntoView({block:"nearest",behavior:"instant"});
  }
  function element(tag, text) {
    const el = document.createElement(tag);
    el.textContent = text;
    return el;
  }
  function render() {
    const key = normal(query.value);
    const terms = query.value.trim().split(/[.\s]+/).map(normal).filter(Boolean);
    const matches = key ? entries.filter(e => terms.every(t => e.haystack.includes(t))).map(e => {
      const weight = e.title === key || e.path === key ? 100 : e.title.startsWith(key) ? 80 :
        e.title.includes(key) ? 65 : e.path.includes(key) ? 55 : e.haystack.includes(key) ? 30 : 0;
      return {...e, score:weight + terms.filter(t => e.title.includes(t)).length * 5};
    }).sort((a,b) => b.score - a.score) : entries.filter(e => e.chapter === e.heading);
    const label = key ? matches.length ? matches.length + (matches.length === 1 ? " result" : " results") :
      "No results. Try a command, a TOML key or a shorter phrase." : "Browse documentation";
    count.textContent = loading ? "Searching documentation…" : label + (partial ? " Some chapters could not be loaded." : "");
    results.replaceChildren();
    selected = -1;
    for (const [index, match] of matches.entries()) {
      const option = document.createElement("a");
      option.id = "match-" + index;
      option.href = match.url;
      option.setAttribute("role","option");
      option.tabIndex = -1;
      if (key) option.append(element("small",[match.chapter, match.context].filter(Boolean).join(" / ")));
      option.append(element("b",match.heading),element("span",match.description));
      option.onclick = () => dialog.close();
      results.append(option);
    }
    results.scrollTop = 0;
    select(matches.length ? 0 : -1);
  }
  function openSearch() {
    expand(false);
    if (!dialog.open) dialog.showModal();
    query.value = "";
    query.focus();
    loadDocs();
    render();
  }
  byId("open-search").onclick = openSearch;
  byId("dismiss").onclick = () => dialog.close();
  dialog.onclick = e => {
    if (e.target !== dialog) return;
    const box = dialog.getBoundingClientRect();
    if (e.clientY < box.top || e.clientY > box.bottom || e.clientX < box.left || e.clientX > box.right) dialog.close();
  };
  query.oninput = render;
  query.onkeydown = e => {
    if (e.isComposing || !results.children.length) return;
    if (e.key === "Enter") { e.preventDefault(); results.children[selected]?.click(); }
    else if (["ArrowUp","ArrowDown"].includes(e.key)) {
      e.preventDefault();
      const length = results.children.length;
      select((selected + (e.key === "ArrowDown" ? 1 : -1) + length) % length);
    }
  };
  document.addEventListener("keydown", e => {
    if (e.key === "Escape" && side.classList.contains("expanded")) {expand(false);menu.focus();}
    if (dialog.open || e.target.matches("input, textarea, [contenteditable]")) return;
    if (e.key === "/" || ((e.metaKey || e.ctrlKey) && e.key.toLowerCase() === "k")) {
      e.preventDefault();
      openSearch();
    }
  });

  // The graph and report use the same 201 recorded coordinates, indexed by simulation step.
  const slider = byId("step");
  if (slider) {
    const xs = JSON.parse(slider.dataset.x);
    const marker = document.querySelector(".cursor");
    const inspect = byId("inspect");
    function update() {
      const step = Number(slider.value);
      const pos = xs[step / Number(slider.step)];
      const name = step.toLocaleString("en-US");
      marker.style.left = 100 * step / Number(slider.max) + "%";
      marker.firstElementChild.style.top = ((5.3-pos)*260+5)/1.4 + "%";
      byId("x-value").textContent = pos.toFixed(4) + " σ";
      slider.setAttribute("aria-valuetext","Step " + name + ", x = " + pos.toFixed(4) + " sigma");
      inspect.textContent = "Open step " + name + " in Workbench";
      const url = new URL(inspect.href);
      url.searchParams.set("step", String(step));
      inspect.href = url;
    }
    slider.oninput = update;
    update();
  }
})();
