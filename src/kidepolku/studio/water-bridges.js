"use strict";

// Keep the pocket membership, one oxygen identity and the endpoint union distinct.
const StudioWaterBridges = (() => {
  const ratio = (row, n) =>
    row.frames.length +
    " / " +
    n +
    " · " +
    +((100 * row.frames.length) / n).toFixed(1) +
    "%";
  const same = (first, second) => first.every((serial, i) => serial === second[i]);
  function csv(s, bridges) {
    const lines = [
      bridges
        ? "ensemble,frame,step,time_ps,oxygen,protein_D_H_A,ligand_D_H_A,protein_nm,ligand_nm,protein_angle_deg,ligand_angle_deg,path_match,same_water,any_water"
        : "ensemble,frame,step,time_ps,oxygen,nearest_protein,nearest_ligand,protein_nm,ligand_nm,in_pocket,bridging",
    ];
    const body = bridges ? s.paths : s.waters;
    for (const row of body) {
      const triple = bridges ? s.bridges.find((r) => same(r.serials, row.serials)) : null;
      const ends = bridges ? connection(s, row) : null;
      s.steps.forEach((step, i) => {
        const fields = bridges
          ? [
              row.serials[1],
              row.protein.serials.join(" "),
              row.ligand.serials.join(" "),
              row.protein.distance_nm[i],
              row.ligand.distance_nm[i],
              row.protein.angle_deg[i],
              row.ligand.angle_deg[i],
              +row.frames.includes(i),
              +triple.frames.includes(i),
              +ends.frames.includes(i),
            ]
          : [
              row.oxygen,
              row.protein_serials[i],
              row.ligand_serials[i],
              row.protein_nm[i],
              row.ligand_nm[i],
              +row.frames.includes(i),
              +row.bridge_frames.includes(i),
            ];
        lines.push([s.ensemble, i, step, s.times_ps[i], ...fields].join(","));
      });
    }
    return lines.join("\r\n") + "\r\n";
  }
  function connection(s, row) {
    return s.connections.find((r) => same(r.serials, [row.serials[0], row.serials[2]]));
  }
  function display(area, data, s, scene) {
    disposeMotion?.();
    const tabs = node("div", "", "map-kinds");
    const detail = node("div");
    const save = node("div", "", "analysis-actions");
    for (const [text, bridge] of [
      ["Pocket waters", false],
      ["Bridge paths", true],
    ]) {
      const button = btn(text + " CSV", () =>
        download(s.ensemble + (bridge ? "-bridges.csv" : "-waters.csv"), csv(s, bridge)),
      );
      button.disabled = !(bridge ? s.paths : s.waters).length;
      save.append(button);
    }
    save.append(btn("Water JSON", () => download("water-bridges.json", data)));
    const warning =
      data.limits +
      (data.minimization === "constrained_cap_observed"
        ? " A parent minimization pass hit the iteration limit."
        : "");
    area.replaceChildren(
      tabs,
      detail,
      save,
      node("p", warning, "complex-limit"),
      fold(
        "Rules and file hashes",
        JSON.stringify({ ...data, stages: undefined }, null, 2),
      ),
    );
    const byId = new Map(s.view.atoms.map((a) => [a.serial, a]));
    const title = (id) => byId.get(id).name + " #" + id;
    let timer, viewer;
    function cleanup() {
      clearInterval(timer);
      timer = null;
      viewer?.dispose();
      viewer = null;
    }
    disposeMotion = cleanup;
    function inspect(bridge) {
      cleanup();
      for (const b of tabs.children)
        b.setAttribute("aria-pressed", b.dataset.tab === (bridge ? "bridges" : "waters"));
      const rows = bridge ? s.bridges : s.waters;
      const rule = node("p", bridge ? data.rules.bridge : data.rules.pocket, "map-rule");
      detail.replaceChildren(rule);
      if (!rows.length) {
        detail.append(
          node(
            "p",
            bridge
              ? "No single-water bridge passed in these frames. A nearby oxygen alone cannot establish a bridge."
              : "No water oxygen met both distance tests in these frames.",
            "map-empty",
          ),
        );
        return;
      }
      const grid = node("div", "", "map-grid hydration-grid"),
        aside = node("div"),
        main = node("div");
      const list = node("div", "", "map-residues");
      const header = node("div", "", "map-line");
      header.append(
        node("strong", bridge ? "Residue · water" : "Water oxygen"),
        node("small", "Frames"),
      );
      aside.append(
        header,
        list,
        node(
          "small",
          bridge
            ? "Each row keeps one oxygen and one pair of endpoint atoms. Switching H sites can preserve the bridge."
            : "Each row follows one system PDB oxygen serial. Protein and ligand neighbours can change.",
        ),
      );
      const bar = node("div", "", "map-line"),
        heading = node("strong");
      const chooser = node("select");
      chooser.setAttribute("aria-label", "Hydrogen path");
      bar.append(heading, chooser);
      const stage = node("div", "", "explorer-stage");
      const status = node("strong"),
        measure = node("span");
      const stats = node("div", "", "map-line");
      stats.append(status, measure);
      const tracks = node("div", "", "water-tracks");
      const slider = node("input");
      Object.assign(slider, {
        type: "range",
        min: "0",
        max: String(s.frames - 1),
        value: "0",
        step: "1",
      });
      slider.setAttribute("aria-label", "Water frame");
      const play = btn("Play", () => {
        if (timer) return stop();
        if (+slider.value === s.frames - 1) draw(0);
        play.textContent = "Pause";
        timer = setInterval(() => {
          draw(+slider.value + 1);
          if (+slider.value === s.frames - 1) stop();
        }, 220);
      });
      const reset = btn("Reset view");
      const playback = node("div", "", "explorer-play");
      const clock = node("output"),
        evidence = node("small", "", "map-identity"),
        note = node("small");
      playback.append(play, slider, clock, reset);
      main.append(bar, stage, stats, tracks, playback, evidence, note);
      grid.append(aside, main);
      detail.append(grid);
      viewer = scene(stage, s.view, reset, note, true);
      let row, water, path, ends;
      function stop() {
        clearInterval(timer);
        timer = null;
        play.textContent = "Play";
      }
      function draw(i, fit = false) {
        slider.value = i;
        clock.textContent = "Frame " + i + " · " + s.times_ps[i] + " ps";
        slider.setAttribute("aria-valuetext", clock.textContent);
        const serials = bridge
          ? row.serials
          : [water.protein_serials[i], water.oxygen, water.ligand_serials[i]];
        const residue = byId.get(serials[0]).residue;
        const present = row.frames.includes(i);
        const pathHit = bridge && path.frames.includes(i);
        const others = bridge
          ? ends.oxygen_serials_by_frame[i].filter((id) => id !== water.oxygen)
          : [];
        status.textContent = bridge
          ? pathHit
            ? "Bridge match"
            : present
              ? "Different H path"
              : others.length
                ? "Different water"
                : "No bridge"
          : present
            ? water.bridge_frames.includes(i)
              ? "Bridging"
              : "In pocket"
            : "Outside pocket";
        status.classList.toggle("match", present);
        const legText = (name, side) =>
          name +
          " " +
          side.distance_nm[i].toFixed(4) +
          " nm · " +
          side.angle_deg[i].toFixed(1) +
          "°";
        measure.textContent = bridge
          ? legText("Protein", path.protein) + "  /  " + legText("Ligand", path.ligand)
          : "Protein " +
            water.protein_nm[i].toFixed(4) +
            " nm  /  Ligand " +
            water.ligand_nm[i].toFixed(4) +
            " nm";
        const describe = (leg) => leg.serials.map(title).join(" → ");
        evidence.textContent = bridge
          ? "D → H → A · " +
            describe(path.protein) +
            "  /  " +
            describe(path.ligand) +
            (others.length ? " · Other O serials " + others.join(", ") : "")
          : residue +
            " " +
            title(serials[0]) +
            " · water " +
            title(water.oxygen) +
            " · ligand " +
            title(serials[2]);
        for (const strip of tracks.querySelectorAll(".map-timeline")) {
          strip.querySelector(".current")?.classList.remove("current");
          strip.children[i].classList.add("current");
        }
        viewer.draw(
          {
            serials,
            residue,
            water,
            extraHydrogens: bridge ? [path.protein.serials[1], path.ligand.serials[1]] : [],
            frames: bridge ? path.frames : row.frames,
          },
          i,
          fit,
        );
      }
      slider.oninput = () => {
        stop();
        draw(+slider.value);
      };
      function track(label, item) {
        const line = node("div");
        const strip = node("div", "", "map-timeline");
        s.times_ps.forEach((t, i) => {
          const tick = node("span", "", item.frames.includes(i) ? "present" : "");
          tick.title = t + " ps · " + (item.frames.includes(i) ? "match" : "no match");
          tick.onclick = () => {
            stop();
            draw(i);
          };
          strip.append(tick);
        });
        line.append(node("span", label), strip, node("strong", ratio(item, s.frames)));
        tracks.append(line);
      }
      function focus() {
        stop();
        tracks.replaceChildren();
        if (bridge) {
          path = s.paths[+chooser.value];
          track("Selected H path", path);
          track("Same water", row);
          track("Any water", ends);
        } else {
          track("In pocket", row);
          track("Bridging", { frames: water.bridge_frames });
        }
        note.textContent =
          "Longest run with this water · " +
          row.longest_samples +
          " samples. Drag to rotate or pick an atom. Dashes mark distances.";
        draw(bridge ? path.frames[0] : row.frames[0], true);
      }
      chooser.onchange = focus;
      function choose(index) {
        Array.from(list.children).forEach((b, j) =>
          b.setAttribute("aria-pressed", index === j),
        );
        row = rows[index];
        water = bridge ? s.waters.find((w) => w.oxygen === row.serials[1]) : row;
        heading.textContent = bridge
          ? row.residue +
            " " +
            byId.get(row.serials[0]).name +
            " · O #" +
            water.oxygen +
            " · ligand " +
            byId.get(row.serials[2]).name
          : water.sites[0] + " · O #" + water.oxygen;
        chooser.replaceChildren();
        if (bridge) {
          ends = connection(s, row);
          s.paths.forEach((r, j) => {
            if (same(row.serials, r.serials))
              chooser.add(
                new Option(
                  "H sites · #" + r.protein.serials[1] + " / #" + r.ligand.serials[1],
                  j,
                ),
              );
          });
        }
        chooser.hidden = chooser.options.length < 2;
        focus();
      }
      rows.forEach((r, j) => {
        const b = btn("", () => choose(j), "map-residue");
        const mini = node("div", "", "map-mini");
        for (let i = 0; i < s.frames; i++)
          mini.append(node("span", "", r.frames.includes(i) ? "present" : ""));
        b.append(
          node(
            "strong",
            bridge
              ? r.residue + " " + byId.get(r.serials[0]).name + " · #" + r.serials[1]
              : "O #" + r.oxygen,
          ),
          node("span", r.frames.length + " / " + s.frames),
          mini,
        );
        list.append(b);
      });
      choose(0);
    }
    for (const [label, bridge, count] of [
      ["Pocket waters", false, s.waters.length],
      ["Single-water bridges", true, s.bridges.length],
    ]) {
      const button = btn("", () => inspect(bridge));
      button.dataset.tab = bridge ? "bridges" : "waters";
      button.append(label, node("span", count));
      tabs.append(button);
    }
    inspect(s.bridges.length > 0);
  }
  return { display };
})();
