"use strict";

// Public queries never contain local models or project data.
const StudioDatabases = (() => {
  const sources = {
    compounds: ["Compounds", "PubChem", "hex"],
    proteins: ["Proteins", "UniProtKB", "protein"],
    peptides: ["Peptides", "UniProtKB · parent entries", "chain"],
    structures: ["PDB structures", "PDBe", "cube"],
  };

  function glyph(id) {
    const i = node("i");
    i.dataset.i = id;
    icon(i);
    return i;
  }

  function link(label, url) {
    const anchor = node("a", label + " ↗");
    anchor.href = url;
    anchor.target = "_blank";
    anchor.rel = "noreferrer";
    return anchor;
  }

  function useCompound(req, page, hit) {
    if (document.body.dataset.profile) StudioModes.activate("general", false);
    const mode = req.mode === "exact" ? "name" : req.mode;
    document.querySelector('#modes [data-mode="' + mode + '"]').click();
    closeSuggestions();
    searchSequence++;
    $("query").value = req.query;
    $("exact").checked = req.mode === "exact";
    $("samples").hidden = false;
    showSearchResults(req, page);
    choose(hit);
  }

  function resultRow(scope, row, action) {
    const b = btn("", action, "db-hit");
    const text = node("span");
    let title = row.title, summary;
    if (scope === "compounds") {
      if (row.thumb || row.image) {
        const image = node("img");
        image.src = row.thumb || row.image;
        image.alt = "";
        b.append(image);
      }
      summary = recordSummary(row) + " · " + row.charge + " e · " + row.originLabel;
    } else if (scope === "structures") {
      summary = [row.id, row.method].filter(Boolean).join(" · ");
    } else {
      const feature = row.peptides[0];
      if (feature) title = feature.name;
      summary = row.id + " · " + row.species;
      if (feature) {
        if (feature.start) summary += " · " + (feature.end - feature.start + 1) + " aa";
        text.append(node("small", "Parent · " + row.title));
        if (row.peptides.length > 1)
          text.append(node("small", row.peptides.length + " peptide annotations on this entry"));
      } else {
        summary += " · " + row.length + " aa";
      }
      if (row.reviewed) summary += " · reviewed";
    }
    text.prepend(node("strong", title), node("small", summary));
    if (row.iupac && row.iupac.toLowerCase() !== title.toLowerCase()) {
      const systematic = node("small", row.iupac, "db-systematic");
      systematic.title = row.iupac;
      text.append(systematic);
    }
    b.append(text, glyph("right"));
    return b;
  }

  function sequenceBlock(title, sequence, header, filename) {
    const block = node("div", "", "db-sequence");
    const save = btn("Save FASTA", () => {
      const lines = sequence.match(/.{1,60}/g);
      download(filename + ".fasta", ">" + header + "\n" + lines.join("\n") + "\n");
    }, "link");
    const bar = node("div", "", "line");
    bar.append(node("strong", title + " · " + sequence.length + " aa"), save);
    block.append(bar, node("pre", sequence));
    return block;
  }

  function proteinPanel(panel, r, selected, showStructure) {
    panel.append(
      node("h2", r.title),
      node("p", r.id + " · " + r.species + " · " + r.sequence.length + " aa"),
      link("UniProtKB entry", "https://www.uniprot.org/uniprotkb/" + r.id + "/entry"),
    );
    const whole = sequenceBlock(
      "Canonical sequence", r.sequence, r.id + " " + r.title + " [" + r.species + "]", r.id,
    );
    if (!selected) panel.append(whole);
    if (r.peptides.length) {
      panel.append(
        node("h3", "Annotated peptides"),
        node("p", "One-based positions on the parent. Sequence fragments omit chemical modifications and crosslinks."),
      );
      const parts = [...r.peptides];
      if (selected) {
        const matches = (p) => p.name === selected.name && p.start === selected.start &&
          p.end === selected.end && p.id === selected.id;
        if (!parts.some(matches))
          throw Error("The selected peptide annotation changed. Review the current UniProt entry.");
        parts.sort((a, b) => Number(matches(b)) - Number(matches(a)));
      }
      for (const peptide of parts) {
        const { name, start, end } = peptide;
        if (start === null || end === null) {
          panel.append(node("p", name + " · uncertain boundaries. No fragment extracted."));
          continue;
        }
        panel.append(sequenceBlock(
          name + " · " + start + "–" + end, r.sequence.slice(start - 1, end),
          r.id + "/" + start + "-" + end + " " + name + " [" + r.species + "] unmodified fragment",
          r.id + "-" + start + "-" + end,
        ));
      }
    }
    if (selected) panel.append(whole);
    panel.append(
      node("h3", "Structures for the parent accession"),
      node("p", "A linked structure may contain only part of the sequence, other chains or a complex. Check residue coverage separately."),
    );
    const menu = node("div", "", "db-controls");
    if (r.pdb.length) {
      const ids = node("select");
      ids.setAttribute("aria-label", "Linked PDB entry");
      for (const id of r.pdb) ids.add(new Option(id, id));
      menu.append(ids, btn("Open PDB", () => showStructure("pdb", ids.value)));
    }
    menu.append(btn("Try AlphaFold model", () => showStructure("alphafold", r.id)));
    panel.append(menu);
  }

  function structurePanel(panel, r) {
    const predicted = r.kind === "alphafold";
    panel.append(
      node("h2", (predicted ? "AlphaFold DB prediction" : "RCSB PDB") + " · " + r.id),
      node("p", "Chains " + r.chains.join(", ") +
        (predicted ? " · mean Cα pLDDT " + r.confidence.toFixed(2)
          : r.resolution_nm ? " · resolution " + fmt(r.resolution_nm) + " nm" : "")),
    );
    const controls = node("div", "", "db-controls");
    controls.append(
      btn("Save PDB", () => download((predicted ? "AF-" : "") + r.id + ".pdb", r.pdb_text)),
      link("Source entry", predicted ? "https://alphafold.ebi.ac.uk/entry/" + r.id :
        "https://www.rcsb.org/structure/" + r.id),
    );
    const stage = node("div", "", "db-model");
    panel.append(stage, controls, node("p", "Preview of the first deposited model. Alternate sites may be hidden. Save PDB retains the complete source file."));
    for (const warning of r.warnings) panel.append(node("small", warning));
    let viewer, observer;
    function dispose() {
      observer?.disconnect();
      viewer?.destroy();
    }
    try {
      const first = r.pdb_text.split(/^ENDMDL/m, 1)[0];
      if ((first.match(/^(ATOM  |HETATM)/gm) || []).length > 50000)
        throw Error("Preview size limit");
      viewer = (window.$3Dmol || window["3Dmol"]).createViewer(stage, {
        backgroundColor: 0x0d2135, antialias: true, disableFog: true,
      });
      const model = viewer.addModel(first, "pdb");
      if (!model.selectedAtoms({}).length) throw Error("Empty structure");
      function draw(sticks) {
        model.setStyle({}, sticks ? { stick: { radius: 0.18 } } : {
          cartoon: { color: "spectrum", arrows: true },
        });
        if (!sticks) model.setStyle({ hetflag: true, not: { resn: "HOH" } }, { stick: { radius: 0.13 } });
        viewer.render();
      }
      draw(false);
      function fit() {
        viewer.zoomTo();
        viewer.zoom(Math.min(1.2, 1.15 * stage.clientWidth / stage.clientHeight));
        viewer.render();
      }
      fit();
      controls.append(
        btn("Ribbon", () => draw(false)), btn("Sticks", () => draw(true)),
        btn("Fit", fit),
      );
      observer = new ResizeObserver(() => viewer.resize());
      observer.observe(stage);
    } catch {
      dispose();
      stage.replaceChildren(node("p", "Preview unavailable. Save the original PDB to inspect it locally.", "error"));
      return null;
    }
    return dispose;
  }

  function open(initial) {
    if (!catalog || demo || catalog.offline) return;
    const dialog = node("dialog", "", "db-dialog");
    dialog.setAttribute("aria-labelledby", "db-title");
    const header = node("div", "", "line modalbar");
    const title = node("h2", "Online databases");
    title.id = "db-title";
    title.prepend(glyph("db"));
    const close = btn("", () => dialog.close(), "icon");
    dialog.onkeydown = (event) => {
      if (event.key === "Escape" && !event.isComposing) {
        event.preventDefault();
        dialog.close();
      }
    };
    close.setAttribute("aria-label", "Close online search");
    close.append(glyph("close"));
    header.append(title, close);
    const form = node("form", "", "db-form");
    const tabs = node("div", "", "db-tabs");
    const searchBar = node("div", "", "db-bar");
    const field = node("input");
    field.type = "search";
    field.autocomplete = "off";
    field.spellcheck = false;
    field.maxLength = 100;
    field.required = true;
    field.setAttribute("aria-label", "Public database query");
    const submit = node("button", "Search", "primary");
    submit.append(glyph("search"));
    const mode = node("select");
    mode.setAttribute("aria-label", "Compound search type");
    for (const [value, label] of Object.entries({
      exact: "Complete name", name: "Related names", formula: "Formula", smiles: "SMILES",
    })) mode.add(new Option(label, value));
    searchBar.append(mode, field, submit);
    const notice = node("small");
    const shortcuts = node("div", "", "db-shortcuts");
    const results = node("div", "", "db-results");
    const detail = node("div", "", "db-detail");
    form.append(tabs, searchBar, notice, shortcuts);
    dialog.append(header, form, results, detail);
    let scope, generation = 0, viewing = 0, timer, dispose, lastFocus;
    const valid = (seq) => dialog.open && seq === generation;

    function resetDetail() {
      ++viewing;
      dispose?.();
      dispose = null;
      detail.hidden = true;
      detail.replaceChildren();
      results.hidden = false;
    }

    async function inspect(kind, id, row, parent) {
      resetDetail();
      const seq = viewing;
      detail.hidden = false;
      results.hidden = true;
      const back = btn(parent ? "Back to protein" : "Back to results", () => {
        if (parent) inspect("uniprot", parent.id, parent);
        else {
          resetDetail();
          lastFocus?.focus();
        }
      }, "link");
      const content = node("div");
      const status = node("p", "Retrieving " + id + "…");
      content.append(status);
      detail.append(back, content);
      dialog.scrollTop = 0;
      back.focus();
      try {
        const r = await api("database-record", { kind, id });
        if (!dialog.open || seq !== viewing) return;
        content.replaceChildren();
        if (kind === "uniprot") {
          if (r.species !== row.species || r.sequence.length !== row.length)
            throw Error("The entry differs from the search result. Review UniProt before continuing.");
          proteinPanel(content, r, row.peptides[0], (provider, code) => inspect(provider, code, null, row));
        } else dispose = structurePanel(content, r);
        content.append(fold("Source, retrieval time and SHA-256", JSON.stringify(r.evidence, null, 2)));
      } catch (error) {
        if (!dialog.open || seq !== viewing) return;
        content.replaceChildren(failure(error));
        if (kind === "pdb")
          content.append(link("Check structures and mmCIF availability", "https://www.rcsb.org/structure/" + encodeURIComponent(id)));
      }
    }

    function section(key, query, typing, seq) {
      const [label, provider, icon] = sources[key];
      const box = node("section", "", "db-section");
      box.dataset.scope = key;
      const heading = node("div", "", "line");
      const headingLabel = node("h2", label);
      headingLabel.prepend(glyph(icon));
      heading.append(headingLabel, node("small", provider));
      const total = node("small");
      total.setAttribute("role", "status");
      const list = node("div", "", "db-list");
      const nav = node("div", "", "db-controls");
      box.append(heading, total, list, nav);
      results.append(box);
      const pages = [null];
      let request = 0;
      const matches = (id) => valid(seq) && id === request;

      async function load(index, method, hints = false, waits = 0) {
        const id = ++request;
        const compound = key === "compounds";
        const req = { query, page: index + 1, mode: method };
        function showRows(page) {
          list.replaceChildren();
          for (const row of page.rows) {
            const b = resultRow(key, row, () => {
              if (compound) {
                if (document.body.dataset.profile &&
                    !window.confirm("Switch to General to open this compound? This closes your current analysis. Export unsaved results first.")) return;
                dialog.close();
                useCompound(req, page, row);
              } else {
                lastFocus = b;
                inspect(key === "structures" ? "pdb" : "uniprot", row.id, row);
              }
            });
            list.append(b);
          }
          list.scrollTop = 0;
        }
        list.replaceChildren();
        nav.replaceChildren();
        total.textContent = "Searching…";
        try {
          if (compound && hints) {
            const prefix = query.toLowerCase();
            const local = catalog.hints.name.filter((s) => s.startsWith(prefix)).slice(0, 6);
            const live = /^[a-z][a-z0-9-]{2,39}$/.test(prefix);
            const drawNames = (names) => {
              list.replaceChildren();
              const shown = new Set();
              for (const word of [...names, ...local]) {
                if (shown.has(word.toLowerCase())) continue;
                shown.add(word.toLowerCase());
                const pick = btn(word, () => {
                  field.value = word;
                  run(false);
                }, "db-suggestion");
                pick.append(node("small", names.includes(word) ? "PubChem" : "Local"));
                list.append(pick);
                if (shown.size === 8) break;
              }
            };
            drawNames([]);
            total.textContent = live ? "Looking up names…" : "Submit to search PubChem";
            nav.append(btn("Find exact records", () => load(0, "exact"), "link"));
            if (live) {
              try {
                const hints = await api("suggest", { prefix });
                if (!matches(id)) return;
                drawNames(hints.names);
                total.textContent = "Name suggestions · select or submit your own";
              } catch {
                if (matches(id)) total.textContent = "Live hints unavailable. Submit to search.";
              }
            }
            return;
          }
          if (compound) showRows(combinedPage(req, { rows: [], total: 0, page: 1, pages: 1, localOnly: true }));
          let page = compound
            ? await api("search", req)
            : await api("discover", { query, scope: key, page: index + 1, cursor: pages[index] });
          if (!matches(id)) return;
          if (page.wait) {
            const resume = page.deferred && page.wait <= 60 && waits < 2;
            const deadline = Date.now() + page.wait * 1000;
            while (matches(id) && deadline > Date.now()) {
              total.textContent = "PubChem busy · " + (resume ? "continuing" : "retry") +
                " in " + Math.ceil((deadline - Date.now()) / 1000) + " s";
              await new Promise((resolve) => setTimeout(resolve, 1000));
            }
            if (!matches(id)) return;
            if (resume) return load(index, method, false, waits + 1);
            total.textContent = "PubChem paused requests.";
            nav.append(btn("Try again", () => load(index, method)));
            return;
          }
          if (compound) page = combinedPage(req, page);
          total.textContent = page.total
            ? fmt(page.total) + (key === "peptides"
              ? (page.total === 1 ? " parent entry" : " parent entries")
              : (page.total === 1 ? " record" : " records")) +
              " · page " + (index + 1)
            : "No matching records";
          if (page.extra) total.textContent = page.extra + " local · " +
            (page.total ? "PubChem " + total.textContent : "No PubChem matches");
          showRows(page);
          if (index) nav.append(btn("Previous", () => load(index - 1, method), "link"));
          if (compound ? page.page < page.pages : page.next) {
            pages[index + 1] = page.next ?? null;
            nav.append(btn("Next", () => load(index + 1, method), "link"));
          }
          if (compound && method === "exact")
            nav.append(btn("Related names", () => load(0, "name"), "link"));
        } catch (error) {
          if (!matches(id)) return;
          total.textContent = "Search incomplete";
          list.prepend(failure(error));
          nav.append(btn("Retry", () => load(index, method), "link"));
        }
      }
      load(0, scope === "compounds" ? mode.value : "exact", typing);
    }

    function run(typing) {
      clearTimeout(timer);
      resetDetail();
      const seq = ++generation;
      const query = field.value.trim();
      results.replaceChildren();
      shortcuts.hidden = !!query || (!mode.hidden && ["formula", "smiles"].includes(mode.value));
      if (!query) return;
      const kinds = scope === "all" ? Object.keys(sources) : [scope];
      results.classList.toggle("db-grid", scope === "all");
      if (typing && !mode.hidden && ["formula", "smiles"].includes(mode.value)) return;
      for (const key of kinds) {
        if (typing && key !== "compounds" && query.length < 2) continue;
        section(key, query, typing, seq);
      }
    }

    function typing() {
      ++generation;
      clearTimeout(timer);
      resetDetail();
      results.replaceChildren();
      shortcuts.hidden = !!field.value.trim() || (!mode.hidden && ["formula", "smiles"].includes(mode.value));
      timer = setTimeout(() => run(true), 500);
    }

    function change(next) {
      if (!mode.hidden && ["formula", "smiles"].includes(mode.value)) field.value = "";
      scope = next;
      field.maxLength = 100;
      mode.hidden = next !== "compounds";
      mode.value = "exact";
      for (const tab of tabs.children)
        tab.setAttribute("aria-pressed", String(tab.dataset.scope === scope));
      field.placeholder = {
        all: "Name, UniProt accession or PDB ID",
        proteins: "e.g. insulin or P01308",
        peptides: "e.g. oxytocin",
        structures: "e.g. ubiquitin or 1UBQ",
        compounds: "e.g. caffeine",
      }[next];
      const service = { compounds: "PubChem", structures: "PDBe", all: "PubChem, UniProt and PDBe" }[scope] || "UniProt";
      notice.textContent = "Public names go to " + service + " as you type. Keep confidential queries offline.";
      shortcuts.replaceChildren(node("small", "Try"));
      const samples = {
        all: ["Caffeine", "Insulin", "Oxytocin", "1UBQ"],
        compounds: ["Caffeine", "Methane", "Ethanol"],
        proteins: ["Insulin", "Ubiquitin", "P01308"],
        peptides: ["Oxytocin", "Glucagon", "Insulin"],
        structures: ["1UBQ", "Insulin", "Oxytocin"],
      };
      for (const word of samples[scope])
        shortcuts.append(btn(word, () => { field.value = word; run(false); }, "light"));
      field.focus();
      run(false);
    }

    for (const key of ["all", ...Object.keys(sources)]) {
      const tab = btn(key === "all" ? "All" : sources[key][0], () => change(key), "db-tab");
      tab.dataset.scope = key;
      tabs.append(tab);
    }
    mode.onchange = () => {
      field.value = "";
      const literal = ["formula", "smiles"].includes(mode.value);
      field.maxLength = mode.value === "smiles" ? 256 : 100;
      field.placeholder = literal ? (mode.value === "formula" ? "e.g. C2H6O" : "e.g. CCO") : "e.g. caffeine";
      notice.textContent = literal
        ? "Only pressing Search or Enter sends this query to PubChem. Keep confidential inputs offline."
        : "Public names go to PubChem as you type. Keep confidential queries offline.";
      run(false);
      shortcuts.hidden = literal;
      field.focus();
    };
    field.oninput = typing;
    form.onsubmit = (e) => { e.preventDefault(); run(false); };
    dialog.onclose = () => {
      clearTimeout(timer);
      generation++;
      resetDetail();
      dialog.remove();
    };
    document.body.append(dialog);
    dialog.showModal();
    change(initial);
  }
  return { open };
})();
