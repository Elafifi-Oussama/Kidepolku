"use strict";
const StudioProtein = (() => {
  const options = {
    fold: "3D protein explorer",
    sasa: "SASA · solvent exposure",
    secondary: "DSSP · secondary structure",
    rama: "Ramachandran · φ / ψ",
    backbone: "Hydrogen bonds · backbone scan",
  };
  function csv(r) {
    const lines = [];
    const row = (...values) => lines.push(values.join(","));
    if (r.metric === "fold") row("frame", "time_ps", "serial", "x_nm", "y_nm", "z_nm");
    if (r.metric === "secondary") row("frame", "time_ps", "residue_order", "dssp");
    if (r.metric === "sasa")
      row("frame", "time_ps", "residue_order", "area_nm2", "total_nm2", "refined_total_nm2");
    if (r.metric === "rama") row("frame", "time_ps", "residue_order", "phi_deg", "psi_deg");
    if (r.metric === "backbone")
      row(
        "frame",
        "time_ps",
        "total_present",
        "donor",
        "hydrogen",
        "acceptor",
        "NO_nm",
        "NHO_deg",
        "present",
      );
    r.times_ps.forEach((time, i) => {
      if (r.metric === "fold")
        r.positions_nm[i].forEach((p, j) => row(i, time, r.atom_ids[j], ...p));
      if (r.metric === "secondary") [...r.codes[i]].forEach((c, j) => row(i, time, j + 1, c));
      if (r.metric === "sasa")
        r.area_nm2[i].forEach((a, j) =>
          row(i, time, j + 1, a, r.total_nm2[i], r.refined_nm2[i]),
        );
      if (r.metric === "rama")
        r.phi_deg[i].forEach((a, j) => row(i, time, j + 2, a, r.psi_deg[i][j]));
      if (r.metric === "backbone") {
        if (!r.pairs.length) row(i, time, 0, "", "", "", "", "", "");
        r.pairs.forEach((p) =>
          row(
            i,
            time,
            r.counts[i],
            ...p.atom_ids,
            p.distances_nm[i],
            p.angles_deg[i],
            +p.present[i],
          ),
        );
      }
    });
    return lines.join("\r\n") + "\r\n";
  }
  function show(panel, r, stat, stats, plot) {
    if (r.metric === "fold") return Explorer.show(panel, r);
    const area = r.metric === "sasa",
      hb = r.metric === "backbone",
      rama = r.metric === "rama";
    const key = node("small");
    const select = node("select");
    select.setAttribute("aria-label", hb ? "Backbone pair" : "Inspect residue");
    const labels = hb ? r.pairs.map((p) => p.names.join(" → ")) : r.labels;
    labels.forEach((name, i) => select.add(new Option(name, i)));
    const slider = node("input");
    slider.type = "range";
    slider.min = 0;
    slider.max = r.frames - 1;
    slider.value = 0;
    slider.setAttribute("aria-label", "Protein sample");
    const value = node("output");
    const pick = node("div", "", "protein-pick");
    pick.append(select, slider);
    panel.append(stats, key);
    let draw = () => {};
    if (area || hb) {
      const values = area ? r.total_nm2 : r.counts;
      if (area) {
        stats.append(
          stat("Mean (nm²)", fmt(r.mean_nm2)),
          stat("Probe (nm)", fmt(r.probe_nm)),
          stat("Max |Δ| (nm²)", fmt(r.max_change_nm2)),
        );
        key.textContent =
          "Total area at " +
          r.points +
          " points per atom. Δ compares with " +
          2 * r.points +
          " points. Check resolution separately from sampling uncertainty.";
      } else {
        stats.append(
          stat("Triples seen", r.pairs.length),
          stat("Present throughout", r.pairs.filter((p) => p.occupancy === 1).length),
          stat("Peak per frame", Math.max(...values)),
        );
        key.textContent =
          "N–O < " +
          r.cutoff_nm +
          " nm and N–H–O > " +
          r.angle_deg +
          "°. Explicit backbone sites only. Excludes same and adjacent residues.";
      }
      const graph = plot({ ...r, values }, false);
      panel.append(graph);
      if (!labels.length) return;
      // Keep the frame cursor and the selected residue or hydrogen bond together.
      const cursor = graph.querySelector("input");
      slider.remove();
      const refresh = () => {
        const f = cursor.valueAsNumber,
          j = select.selectedIndex;
        if (area)
          value.textContent =
            r.labels[j] +
            " · " +
            fmt(r.area_nm2[f][j]) +
            " nm² at " +
            fmt(r.times_ps[f]) +
            " ps";
        else {
          const p = r.pairs[j];
          value.textContent =
            p.atom_ids.join(" → ") +
            " · " +
            fmt(p.occupancy * 100) +
            "% overall · " +
            fmt(p.distances_nm[f]) +
            " nm · " +
            fmt(p.angles_deg[f]) +
            "° · " +
            (p.present[f] ? "Present" : "Absent");
        }
      };
      cursor.addEventListener("input", refresh);
      graph.querySelector("svg").addEventListener("click", refresh);
      select.onchange = refresh;
      panel.append(pick, value);
      refresh();
      return;
    }
    const canvas = node("canvas", "", "protein-plot");
    canvas.width = 1000;
    canvas.height = rama ? 1000 : 506;
    canvas.tabIndex = 0;
    const ctx = canvas.getContext("2d");
    canvas.setAttribute(
      "aria-label",
      rama ? "Phi versus psi in degrees" : "DSSP states by residue and frame",
    );
    const ink = "#304960";
    const n = r.labels.length;
    const shade = { H: "#ce484e", E: "#d5941c", C: "#479eab" };
    const meanings = { H: "Helix", E: "Extended", C: "Other" };
    if (rama) {
      key.textContent =
        "φ on the horizontal axis, ψ on the vertical. Select a dot to inspect an internal residue. Termini are omitted. No outlier classification.";
      stats.remove();
    } else {
      for (const c of "HEC") {
        const count = r.codes.join("").split(c).length - 1;
        const item = stat(
          meanings[c] + " · " + c,
          fmt(+((100 * count) / (n * r.frames)).toFixed(2)) + "%",
        );
        item.style.borderTop = "4px solid " + shade[c];
        stats.append(item);
      }
      key.textContent =
        "All assignments across the trajectory. Columns follow residue order. Rows run from the first frame at the top to the last at the bottom.";
    }
    const x = (a) => 540 + a * 2.2,
      y = (a) => 445 - a * 2.2;
    draw = () => {
      const f = slider.valueAsNumber,
        j = select.selectedIndex;
      const prefix = "Frame " + f + " · " + fmt(r.times_ps[f]) + " ps · " + r.labels[j] + " · ";
      ctx.clearRect(0, 0, 1000, 1000);
      ctx.textAlign = "center";
      ctx.textBaseline = "middle";
      if (rama) {
        ctx.fillStyle = ink;
        ctx.font = "29px system-ui";
        for (let a = -180; a <= 180; a += 90) {
          ctx.strokeStyle = a === 0 ? "#95adbd" : "#dce7ec";
          ctx.lineWidth = 2;
          ctx.beginPath();
          ctx.moveTo(x(a), y(-180));
          ctx.lineTo(x(a), y(180));
          ctx.moveTo(x(-180), y(a));
          ctx.lineTo(x(180), y(a));
          ctx.stroke();
          ctx.fillText(a, x(a), 895);
          ctx.fillText(a, 82, y(a));
        }
        ctx.fillText("φ (°)", 540, 957);
        ctx.fillText("ψ", 25, 445);
        const dot = (k, size, color) => {
          ctx.fillStyle = color;
          ctx.beginPath();
          ctx.arc(x(r.phi_deg[f][k]), y(r.psi_deg[f][k]), size, 0, Math.PI * 2);
          ctx.fill();
        };
        for (let k = 0; k < n; k++) dot(k, 9, "#057d86bc");
        dot(j, 16, "#d75126");
        value.textContent =
          prefix +
          "φ " +
          r.phi_deg[f][j].toFixed(2) +
          "° · ψ " +
          r.psi_deg[f][j].toFixed(2) +
          "°";
      } else {
        const w = 900 / n,
          h = 400 / r.frames;
        ctx.font = "23px system-ui";
        r.codes.forEach((row, i) => {
          if (i % Math.ceil(r.frames / 6) === 0) {
            ctx.fillStyle = ink;
            ctx.fillText(i, 38, 53 + (i + 0.5) * h);
          }
          [...row].forEach((c, k) => {
            ctx.fillStyle = shade[c];
            ctx.fillRect(76 + w * k, 53 + h * i, w + 0.4, h + 0.4);
            if (!i && k % Math.ceil(n / 10) === 0) {
              ctx.fillStyle = ink;
              ctx.fillText(k + 1, 76 + (k + 0.5) * w, 24);
            }
          });
        });
        ctx.strokeStyle = "#112944";
        ctx.lineWidth = 4;
        ctx.strokeRect(76 + j * w, 53 + f * h, Math.max(w, 7), Math.max(h, 7));
        const code = r.codes[f][j];
        const hits = r.codes.filter((row) => row[j] === code).length;
        value.textContent =
          prefix +
          meanings[code] +
          " (" +
          code +
          ") · " +
          hits +
          " / " +
          r.frames +
          " frames at this site";
      }
    };
    canvas.onclick = (e) => {
      const rect = canvas.getBoundingClientRect();
      const u = ((e.clientX - rect.left) * 1000) / rect.width,
        v = ((e.clientY - rect.top) * canvas.height) / rect.height;
      if (rama) {
        const f = slider.valueAsNumber;
        const dist = r.phi_deg[f].map((phi, i) =>
          Math.hypot(u - x(phi), v - y(r.psi_deg[f][i])),
        );
        select.selectedIndex = dist.indexOf(Math.min(...dist));
      } else {
        slider.value = Math.floor(((v - 53) / 400) * r.frames);
        select.selectedIndex = Math.min(n - 1, Math.max(0, Math.floor(((u - 76) / 900) * n)));
      }
      draw();
    };
    canvas.onkeydown = (e) => {
      if (!["ArrowUp", "ArrowDown", "ArrowLeft", "ArrowRight"].includes(e.key)) return;
      e.preventDefault();
      if (e.key === "ArrowLeft" || e.key === "ArrowRight")
        select.selectedIndex = Math.min(
          n - 1,
          Math.max(0, select.selectedIndex + (e.key === "ArrowLeft" ? -1 : 1)),
        );
      else slider.value = slider.valueAsNumber + (e.key === "ArrowUp" ? -1 : 1);
      draw();
    };
    slider.oninput = select.onchange = draw;
    panel.append(canvas, pick, value);
    draw();
  }
  return { options, show, csv };
})();
