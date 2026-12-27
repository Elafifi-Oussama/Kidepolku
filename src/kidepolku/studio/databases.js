"use strict";

// Public queries never contain local models or project data.
const StudioDatabases = (() => {
  const t = (text, ...values) => StudioText.t(text, ...values);
  const say = (tag, text, ...values) => node(tag, t(text, ...values));
  const raw = (tag, text, cls = "") => {
    const item = node(tag, text, ("raw " + cls).trim());
    item.dir = "ltr";
    return item;
  };
  const PDB = /^[1-9][a-z0-9]{3}$/i;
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
    const anchor = node("a", t(label) + " ↗");
    anchor.href = url;
    anchor.target = "_blank";
    anchor.rel = "noreferrer";
    return anchor;
  }

  function useCompound(req, page, hit) {
    if (document.body.dataset.profile) StudioModes.activate("general", false);
    StudioPages.show("work");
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

  // One line of a list: the record itself opens, and Simulate stands beside it.
  function resultRow(scope, row, action, simulate) {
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
      summary = [recordSummary(row), row.charge ? row.charge + " e" : "", row.originLabel].filter(Boolean).join(" · ");
    } else if (scope === "structures") {
      summary = [row.id, row.method].filter(Boolean).join(" · ");
    } else {
      const feature = row.peptides[0];
      if (feature) title = feature.name;
      summary = [row.id, row.species].filter(Boolean).join(" · ");
      if (feature) {
        if (feature.start) summary += " · " + (feature.end - feature.start + 1) + " aa";
        text.append(raw("small", "Parent · " + row.title));
        if (row.peptides.length > 1)
          text.append(raw("small", row.peptides.length + " peptide annotations on this entry"));
      } else if (row.length) {
        summary += " · " + row.length + " aa";
      }
      if (row.reviewed) summary += " · reviewed";
    }
    text.prepend(raw("strong", title), raw("small", summary));
    if (row.iupac && row.iupac.toLowerCase() !== title.toLowerCase()) {
      const systematic = raw("small", row.iupac, "db-systematic");
      systematic.title = row.iupac;
      text.append(systematic);
    }
    const open = say("span", "Open");
    open.className = "db-open";
    b.append(text, open);
    const line = node("div", "", "db-row");
    line.append(b);
    if (simulate) {
      const go = btn("Simulate", () => simulate(line), "primary db-go");
      go.setAttribute("aria-label", t("Simulate {0}", title));
      line.append(go);
    }
    return line;
  }

  // A UniProt entry is a sequence. Its coordinates come from the PDB or from a prediction.
  function structures(r, leave, look) {
    const box = node("div", "", "db-structures");
    const line = (label, note, control, simulate, open) => {
      const row = node("div", "", "db-structure");
      const text = node("span");
      text.append(say("strong", label), say("small", note));
      row.append(text);
      if (control) row.append(control);
      if (open) row.append(btn("Open", open));
      row.append(btn("Simulate", () => { leave(); simulate(); }, "primary db-go"));
      box.append(row);
    };
    if (r.pdb.length) {
      const ids = node("select");
      ids.className = "raw";
      ids.dir = "ltr";
      ids.setAttribute("aria-label", t("Linked PDB entry"));
      for (const id of r.pdb) ids.add(new Option(id, id));
      line("Experimental structure", "From the PDB. It may hold only a part of the protein.", ids,
        () => StudioSimulate.start({ database: "RCSB PDB", id: ids.value }, r.title),
        look && (() => look("pdb", ids.value)));
    } else box.append(say("p", "The PDB has no structure of this protein."));
    line("Predicted model", "From AlphaFold. A prediction, not an experiment.", null,
      () => StudioSimulate.start({ database: "AlphaFold DB", id: r.id }, r.title),
      look && (() => look("alphafold", r.id)));
    return box;
  }

  async function chooseStructure(row, line, leave) {
    const next = line.nextElementSibling;
    if (next?.classList.contains("db-structures")) { next.remove(); return; }
    const wait = node("div", "", "db-structures");
    wait.setAttribute("role", "status");
    wait.append(say("p", "Looking for structures…"));
    line.after(wait);
    let found;
    try { found = await api("database-record", { kind: "uniprot", id: row.id }); }
    catch (e) {
      // The prediction is found by the same number, so it can still be tried.
      if (!wait.isConnected) return;
      const box = structures({ id: row.id, title: row.title, pdb: [] }, leave);
      box.firstChild.replaceWith(failure(e));
      wait.replaceWith(box);
      return;
    }
    if (wait.isConnected) {
      const box = structures(found, leave);
      wait.replaceWith(box);
      box.querySelector("select, button").focus();
    }
  }

  function sequenceBlock(title, sequence, header, filename) {
    const block = node("div", "", "db-sequence");
    const save = btn("Save FASTA", () => {
      const lines = sequence.match(/.{1,60}/g);
      download(filename + ".fasta", ">" + header + "\n" + lines.join("\n") + "\n");
    }, "link");
    const bar = node("div", "", "line");
    bar.append(node("strong", title), save);
    block.append(bar, node("pre", sequence));
    return block;
  }

  function proteinPanel(panel, r, selected, showStructure, leave) {
    panel.append(
      node("h2", r.title),
      node("p", r.id + " · " + r.species + " · " + r.sequence.length + " aa"),
      link("UniProtKB entry", "https://www.uniprot.org/uniprotkb/" + r.id + "/entry"),
    );
    const whole = sequenceBlock(
      t("Canonical sequence · {0} aa", r.sequence.length), r.sequence, r.id + " " + r.title + " [" + r.species + "]", r.id,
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
          throw Error(t("The selected peptide annotation changed. Review the current UniProt entry."));
        parts.sort((a, b) => Number(matches(b)) - Number(matches(a)));
      }
      for (const peptide of parts) {
        const { name, start, end } = peptide;
        if (start === null || end === null) {
          panel.append(say("p", "{0} · uncertain boundaries. No fragment extracted.", name));
          continue;
        }
        panel.append(sequenceBlock(
          name + " · " + start + "–" + end + " · " + (end - start + 1) + " aa", r.sequence.slice(start - 1, end),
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
    panel.append(structures(r, leave, showStructure));
  }

  function structurePanel(panel, r, leave) {
    const predicted = r.kind === "alphafold";
    panel.append(
      node("h2", predicted ? t("AlphaFold DB prediction · {0}", r.id) : "RCSB PDB · " + r.id),
      node("p", "Chains " + r.chains.join(", ") +
        (predicted ? " · mean Cα pLDDT " + r.confidence.toFixed(2)
          : r.resolution_nm ? " · resolution " + fmt(r.resolution_nm) + " nm" : "")),
    );
    const controls = node("div", "", "db-controls");
    controls.append(
      btn("Simulate", () => {
        leave();
        StudioSimulate.start({ database: predicted ? "AlphaFold DB" : "RCSB PDB", id: r.id }, r.id);
      }, "primary db-go"),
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

  // Results and records of one search. The dialog of the workspace and the Search page share it.
  function finder({ alive, top, leave, pick, page: whole = false }) {
    const results = node("div", "", "db-results");
    const detail = node("div", "", "db-detail");
    detail.hidden = true;
    let generation = 0, viewing = 0, dispose, lastFocus;
    const valid = (seq) => alive() && seq === generation;

    function resetDetail() {
      ++viewing;
      dispose?.();
      dispose = null;
      detail.hidden = true;
      detail.replaceChildren();
      results.hidden = false;
    }

    // A new search. Answers of an older one are ignored from here on.
    function begin() {
      resetDetail();
      results.replaceChildren();
      return ++generation;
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
      const status = node("p", t("Retrieving {0}…", id));
      content.append(status);
      detail.append(back, content);
      top();
      back.focus();
      try {
        const r = await api("database-record", { kind, id });
        if (!alive() || seq !== viewing) return;
        content.replaceChildren();
        if (kind === "uniprot") {
          if (row.species && (r.species !== row.species || r.sequence.length !== row.length))
            throw Error(t("The entry differs from the search result. Review UniProt before continuing."));
          proteinPanel(content, r, row.peptides[0], (provider, code) => inspect(provider, code, null, row), leave);
        } else dispose = structurePanel(content, r, leave);
        content.append(fold("Source, retrieval time and SHA-256", JSON.stringify(r.evidence, null, 2)));
      } catch (error) {
        if (!alive() || seq !== viewing) return;
        content.replaceChildren(failure(error));
        if (kind === "pdb")
          content.append(link("Check structures and mmCIF availability", "https://www.rcsb.org/structure/" + encodeURIComponent(id)));
      }
    }

    // What Open and Simulate do for one row of each source.
    function line(key, row, req, page) {
      const structure = key === "structures";
      const open = () => {
        if (key === "compounds") {
          if (document.body.dataset.profile &&
              !window.confirm(t("Switch to General to open this compound? This closes your current analysis. Export unsaved results first."))) return;
          leave();
          useCompound(req, page, row);
        } else {
          lastFocus = made.querySelector(".db-hit");
          inspect(structure ? "pdb" : "uniprot", row.id, row);
        }
      };
      const simulate = key === "compounds"
        ? row.local ? null : () => { leave(); StudioSimulate.start({ database: "PubChem", key: row.key }, row.title); }
        : structure ? () => { leave(); StudioSimulate.start({ database: "RCSB PDB", id: row.id }, row.title || row.id); }
          : (place) => chooseStructure(row, place, leave);
      const made = resultRow(key, row, open, simulate);
      return made;
    }

    // An identifier names its record, so it can be used even if the search service is silent.
    function direct(key, id) {
      return line(key, key === "structures" ? { id, title: "PDB " + id, method: "" }
        : { id, title: "UniProt " + id, species: "", peptides: [] });
    }

    function smiles(text) {
      const box = node("section", "", "db-section"), row = node("div", "", "db-row");
      const what = node("div", "", "db-hit db-plain"), words = node("span");
      words.append(raw("strong", text), say("small", "Your own SMILES. Nothing is sent to a database."));
      what.append(words);
      row.append(what, btn("Simulate", () => {
        leave();
        StudioSimulate.start({ database: "SMILES", smiles: text, name: "molecule" }, text);
      }, "primary db-go"));
      box.append(row);
      results.append(box);
    }

    function section(key, query, method, typing, seq) {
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
          list.replaceChildren(...page.rows.map((row) => line(key, row, req, page)));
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
                const choice = btn(word, () => pick(word), "db-suggestion");
                choice.append(node("small", names.includes(word) ? "PubChem" : "Local"));
                list.append(choice);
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
              total.textContent = t(resume ? "PubChem is busy. It goes on in {0} s." : "PubChem is busy. Try again in {0} s.",
                Math.ceil((deadline - Date.now()) / 1000));
              await new Promise((resolve) => setTimeout(resolve, 1000));
            }
            if (!matches(id)) return;
            if (resume) return load(index, method, false, waits + 1);
            total.textContent = "PubChem paused requests.";
            nav.append(btn("Try again", () => load(index, method)));
            return;
          }
          if (compound) page = combinedPage(req, page);
          // One field for everybody: a name that is not complete is looked for as a part of names.
          if (whole && compound && method === "exact" && !page.rows.length) return load(0, "name");
          const count = page.total + (page.extra || 0);
          total.textContent = count ? t(pages[1] || page.next || page.pages > 1 ? "{0} found · page {1}" : "{0} found", fmt(count), index + 1)
            : "Nothing found";
          showRows(page);
          box.classList.toggle("none", !page.rows.length);
          if (index) nav.append(btn("Previous", () => load(index - 1, method), "link"));
          if (compound ? page.page < page.pages : page.next) {
            pages[index + 1] = page.next ?? null;
            nav.append(btn("Next", () => load(index + 1, method), "link"));
          }
          if (compound && method === "exact")
            nav.append(btn("Related names", () => load(0, "name"), "link"));
        } catch (error) {
          if (!matches(id)) return;
          if (catalog.offline && whole) {
            // The examples on the page are all that an offline session can offer for a new name.
            total.textContent = list.childElementCount ? t("{0} found", list.childElementCount) : "Nothing found";
            nav.append(say("small", "This session is offline. Only examples and saved records are searched."));
            return;
          }
          total.textContent = "Search incomplete";
          const known = key === "structures" ? PDB.test(query) : key === "proteins" && whole === "uniprot";
          if (known) list.replaceChildren(direct(key, query.toUpperCase()));
          list.prepend(failure(error));
          nav.append(btn("Retry", () => load(index, method), "link"));
        }
      }
      load(0, method, typing);
    }
    return { results, detail, begin, section, direct, smiles, valid,
      stop: () => { ++generation; resetDetail(); }, exact: (kind) => { whole = kind; } };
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
    const find = finder({ alive: () => dialog.open, top: () => { dialog.scrollTop = 0; },
      leave: () => dialog.close(), pick: (word) => { field.value = word; run(false); } });
    const results = find.results;
    form.append(tabs, searchBar, notice, shortcuts);
    dialog.append(header, form, results, find.detail);
    let scope, timer;

    function run(typing) {
      clearTimeout(timer);
      const seq = find.begin();
      const query = field.value.trim();
      shortcuts.hidden = !!query || (!mode.hidden && ["formula", "smiles"].includes(mode.value));
      if (!query) return;
      const kinds = scope === "all" ? Object.keys(sources) : [scope];
      results.classList.toggle("db-grid", scope === "all");
      if (typing && !mode.hidden && ["formula", "smiles"].includes(mode.value)) return;
      for (const key of kinds) {
        if (typing && key !== "compounds" && query.length < 2) continue;
        find.section(key, query, scope === "compounds" ? mode.value : "exact", typing, seq);
      }
    }

    function typing() {
      clearTimeout(timer);
      find.begin();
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
      notice.textContent = t("Public names go to {0} as you type. Keep confidential queries offline.", service);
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
      find.stop();
      dialog.remove();
    };
    document.body.append(dialog);
    dialog.showModal();
    change(initial);
  }

  // One field for names, formulas, SMILES and identifiers. It sends nothing while you type.
  function box(value = "", go = page) {
    const form = node("form", "", "find-box");
    form.setAttribute("role", "search");
    const field = node("input");
    Object.assign(field, { type: "search", autocomplete: "off", spellcheck: false, maxLength: 256,
      value, placeholder: t("Name, formula, SMILES, PDB or UniProt number") });
    // An empty field shows its hint in the direction of the page, a text in its own.
    field.oninput = () => { field.dir = field.value ? "auto" : ""; };
    field.oninput();
    field.setAttribute("aria-label", t("Find a molecule or a protein"));
    if (catalog?.hints) {
      const names = document.getElementById("known-names") || node("datalist");
      if (!names.id) {
        names.id = "known-names";
        for (const word of catalog.hints.name) names.append(new Option(word, word));
        document.body.append(names);
      }
      field.setAttribute("list", "known-names");
    }
    const submit = node("button", t("Search"), "primary");
    submit.prepend(glyph("search"));
    const line = node("div", "", "find-line");
    line.append(field, submit);
    const under = node("div", "", "find-under");
    under.append(say("span", "For example"));
    for (const word of ["caffeine", "insulin", "1UBQ", "CCO"]) {
      const b = raw("button", word, "link");
      b.type = "button";
      b.onclick = () => { field.value = word; go(word); };
      under.append(b);
    }
    under.append(btn("Open a file", () => StudioSimulate.file(), "link find-file"));
    form.append(line, under);
    form.onsubmit = (e) => {
      e.preventDefault();
      if (field.value.trim()) go(field.value.trim());
      else field.focus();
    };
    return form;
  }

  const kinds = { name: "Name", formula: "Formula", smiles: "SMILES", inchikey: "InChIKey",
    pdb: "PDB ID", uniprot: "UniProt number" };
  let asked = null, looking = null;

  // The Search page. With a query it searches, without one it shows the last search.
  function page(query) {
    if ($("modal").open) $("modal").close();
    StudioPages.show("search-page");
    const root = $("search-page");
    if (demo) {
      root.replaceChildren(say("p", "Start the installed app to search and simulate."), raw("pre", "kidepolku studio"));
      return;
    }
    if (typeof query === "string") ask(query);
    else if (!root.childElementCount) frame("");
    focus(root);
  }

  function frame(text) {
    const root = $("search-page");
    const head = node("section", "", "find-head");
    looking?.stop();
    looking = finder({ alive: () => true, top: () => { root.scrollTop = 0; }, leave: () => {}, page: true });
    const chosen = node("div", "", "find-kind");
    head.append(say("h1", "Search"), box(text), chosen);
    root.replaceChildren(head, looking.results, looking.detail);
    if (!text)
      looking.results.append(say("p", catalog.offline
        ? "This session is offline. Examples, saved records, SMILES and your files still work."
        : "Search sends your text to PubChem, UniProt and the PDB. Nothing is sent while you type.", "find-note"));
    return chosen;
  }

  async function ask(text, forced, scope = "all") {
    const chosen = frame(text);
    const seq = looking.begin();
    asked = { text, forced, scope };
    let found = { kind: forced, query: text };
    if (!forced) {
      looking.results.append(say("p", "Searching…"));
      try { found = await api("identify", { query: text }); }
      catch { found = { kind: "name", query: text }; /* The search itself explains a bad text. */ }
      if (!looking.valid(seq)) return;
      looking.results.replaceChildren();
    }
    const { kind, query } = found;
    const select = node("select");
    for (const [value, label] of Object.entries(kinds)) select.add(new Option(t(label), value));
    select.value = kind;
    select.onchange = () => ask(text, select.value);
    const label = node("label");
    label.append(say("span", "Read as"), select);
    chosen.append(label);
    looking.exact(kind);
    let parts = { name: ["compounds", "structures", "proteins"], pdb: ["structures"], uniprot: ["proteins"] }[kind] || ["compounds"];
    if (kind === "name" && !catalog.offline) {
      const tabs = node("div", "", "db-tabs");
      for (const key of ["all", "compounds", "structures", "proteins", "peptides"]) {
        const tab = btn(key === "all" ? "All" : sources[key][0], () => ask(text, "name", key), "db-tab");
        tab.setAttribute("aria-pressed", String(key === scope));
        tabs.append(tab);
      }
      chosen.append(tabs);
      if (scope !== "all") parts = [scope];
    }
    if (kind === "smiles") looking.smiles(query);
    if (catalog.offline && (kind === "pdb" || kind === "uniprot")) {
      const box = node("section", "", "db-section");
      box.append(looking.direct(parts[0], query.toUpperCase()),
        say("small", "This session is offline. The record opens if it was saved here before."));
      looking.results.append(box);
      return;
    }
    if (catalog.offline) parts = ["compounds"];
    looking.results.classList.toggle("db-grid", parts.length > 1);
    for (const key of parts)
      looking.section(key, query, ["name", "pdb", "uniprot"].includes(kind) ? "exact" : kind, false, seq);
  }

  function focus(root) {
    if (window.innerWidth > 700) root.querySelector(".find-line input")?.focus();
  }

  function redraw() {
    if (!$("search-page").childElementCount) return;
    if (asked) ask(asked.text, asked.forced, asked.scope);
    else frame("");
  }
  return { open, page, box, focus, redraw };
})();
