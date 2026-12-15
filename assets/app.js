(() => {
  const $ = selector => document.querySelector(selector);
  const $$ = selector => Array.from(document.querySelectorAll(selector));
  const lang = () => document.documentElement.lang.startsWith("zh") ? "zh" : "en";
  function syncLanguage() {
    $$("option").forEach(el => el.textContent = el.dataset[lang()]);
    if ($("#search")) $("#search").placeholder = $("#search").dataset[lang()];
    if ($("#lang")) $("#lang").setAttribute("aria-label", lang() === "en" ? "切换为中文" : "Switch to English");
  }
  syncLanguage();
  $("#lang").onclick = () => {
    document.documentElement.lang = lang() === "en" ? "zh-Hans" : "en";
    try {localStorage.setItem("mrn-language", document.documentElement.lang)} catch(e){}
    syncLanguage();
  };
  function menu(open) {
    $(".bar").classList.toggle("open",open);
    $(".hamb").setAttribute("aria-expanded",String(open));
  }
  $(".hamb").onclick = () => menu(!$(".bar").classList.contains("open"));
  $("nav").onclick = () => menu(false);
  document.addEventListener("keydown", e => {if (e.key === "Escape") menu(false)});
  const search = $("#search");
  if (search) {
    const rows = $$(".row"), subject = $("#subject"), evidence = $("#evidence");
    const normalize = s => s.toLowerCase().normalize("NFKD").replace(/[\u0300-\u036f]/g,"");
    const params = new URLSearchParams(location.search);
    search.value = params.get("q") || "";
    subject.value = params.get("subject") || "";
    evidence.value = params.get("evidence") || "";
    const texts = rows.map(row => normalize(row.textContent + " " + row.dataset.summary));
    const filter = (write = true) => {
      const terms = normalize(search.value).trim().split(/\s+/);
      let shown = 0;
      rows.forEach((row,i) => {
        row.hidden = (subject.value && subject.value !== row.dataset.cat) ||
          (evidence.value && evidence.value !== row.dataset.status) ||
          !terms.every(w => texts[i].includes(w));
        if (!row.hidden) shown++;
      });
      $("#count").textContent = String(shown).padStart(2,"0");
      $("#empty").hidden = shown !== 0;
      if (write) {
        const url = new URL(location.href);
        for (const [key, field] of [["q",search],["subject",subject],["evidence",evidence]]) {
          if (field.value) url.searchParams.set(key,field.value);
          else url.searchParams.delete(key);
        }
        try {history.replaceState(null,"",url)} catch(e){}
      }
    };
    filter(false);
    window.addEventListener("pageshow", () => filter(false));
    [search,subject,evidence].forEach(f => f.addEventListener("input", () => filter()));
    $("#reset").onclick = () => {search.value = subject.value = evidence.value = ""; filter(); search.focus()};
    document.addEventListener("keydown",e => {
      if(e.key === "/" && !e.ctrlKey && !e.metaKey && !e.altKey && document.activeElement !== search) {
        e.preventDefault(); search.focus();
      }
    });
  }
  const copy = $("#copy");
  if (copy) {
    const label = copy.innerHTML;
    copy.onclick = async () => {
      try {
        await navigator.clipboard.writeText($("#bib").textContent);
        copy.textContent = lang() === "en" ? "Copied" : "已复制";
      } catch(e) {
        const range = document.createRange(), sel = window.getSelection();
        range.selectNodeContents($("#bib")); sel.removeAllRanges(); sel.addRange(range);
        copy.textContent = lang() === "en" ? "Selected · copy manually" : "已选中，请手动复制";
      }
      setTimeout(()=>copy.innerHTML=label,2100);
    };
    const headings = $$("article h2,article h3"), links = $$("aside .toc a");
    const mark = () => {
      const head = headings.filter(h=>h.getBoundingClientRect().top < 120).pop();
      links.forEach(a => a.classList.toggle("active", !!head && decodeURIComponent(a.hash.slice(1))===head.id));
    };
    window.addEventListener("scroll",mark,{passive:true}); mark();
  }
})();
