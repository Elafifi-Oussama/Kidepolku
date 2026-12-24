"use strict";

// Playback uses the saved coordinates and the same camera as the workspace.
const StudioStructure = (() => {
  function movie(panel, r) {
    const canvas = node("canvas");
    canvas.tabIndex = 0;
    canvas.setAttribute(
      "aria-label",
      "3D trajectory. Rotate with arrow keys or drag. Pick sites to inspect.",
    );
    const stage = node("div", "", "trajectory-stage");
    const toolbar = node("div", "", "trajectory-toolbar");
    const slider = node("input");
    slider.type = "range";
    slider.setAttribute("aria-label", "Inspect trajectory frame");
    slider.min = 0;
    slider.max = r.frames - 1;
    slider.value = 0;
    const when = node("output");
    const picked = node("small", "", "trajectory-sites");
    const view = new MoleculeView(canvas, () => {
      const measure = view.measurement();
      picked.textContent = view.picks.length
        ? view.picks.map((i) => r.labels[i - 1]).join(" · ") +
          (measure !== ""
            ? " · " +
              (typeof measure === "number" ? fmt(measure) + "°" : measure) +
              " (Cartesian)"
            : "")
        : "Drag or use arrow keys to rotate. Pick up to three sites for Cartesian measurements.";
    });
    const palette = r.ca
      ? r.labels.map((_, i) => {
          const stops = [
            [44, 65, 155],
            [0, 145, 145],
            [221, 137, 37],
          ];
          const x = (2 * i) / Math.max(1, r.labels.length - 1);
          const n = x < 1 ? 0 : 1;
          return stops[n].map((v, j) => v + (stops[n + 1][j] - v) * (x - n));
        })
      : undefined;
    view.load({
      points: r.positions_nm[0],
      symbols: r.symbols,
      bonds: r.links,
      serials: r.atom_ids,
      ca: r.ca,
      palette,
    });
    const render = () => {
      const i = slider.valueAsNumber;
      const text =
        "Frame " +
        i +
        " / " +
        (r.frames - 1) +
        " · step " +
        r.steps[i] +
        " · " +
        fmt(r.times_ps[i]) +
        " ps";
      when.textContent = text;
      slider.setAttribute("aria-valuetext", text);
      view.frame(r.positions_nm[i]);
      view.change();
    };
    let timer;
    function stop() {
      clearInterval(timer);
      timer = null;
      play.textContent = "Play";
    }
    const play = btn(
      "Play",
      () => {
        if (timer) return stop();
        if (slider.valueAsNumber === r.frames - 1) {
          slider.value = 0;
          render();
        }
        play.textContent = "Pause";
        timer = setInterval(() => {
          if (
            !stage.isConnected ||
            (!stage.closest("#specialty") && !$("modal").open) ||
            document.hidden
          )
            return stop();
          slider.valueAsNumber++;
          render();
          if (slider.valueAsNumber === r.frames - 1) stop();
        }, 125);
      },
      "primary",
    );
    slider.oninput = () => {
      stop();
      render();
    };
    function step(delta) {
      stop();
      slider.value = slider.valueAsNumber + delta;
      render();
    }
    const bounds = [0, 1, 2].map((j) => {
      let lo = Infinity,
        hi = -Infinity;
      for (const frame of r.positions_nm)
        for (const p of frame) {
          lo = Math.min(lo, p[j]);
          hi = Math.max(hi, p[j]);
        }
      return [lo, hi];
    });
    function center() {
      view.reset();
      view.mid = bounds.map(([lo, hi]) => (lo + hi) / 2);
      view.shift = [0, 0];
      view.extents = bounds.map(([lo, hi]) => hi - lo + 0.38);
      render();
    }
    stage.append(canvas);
    toolbar.append(
      play,
      btn("Back", () => step(-1)),
      btn("Next", () => step(1)),
      btn("−", () => view.zoom(0.82)),
      btn("+", () => view.zoom(1.22)),
      btn("Reset view", center),
      btn("Clear picks", () => {
        view.picks = [];
        render();
      }),
    );
    toolbar.children[3].setAttribute("aria-label", "Zoom out");
    toolbar.children[4].setAttribute("aria-label", "Zoom in");
    panel.append(
      node(
        "small",
        r.ca
          ? "Cα trace · blue to amber in file order · guide links only"
          : r.labels.length + " sites · " + r.coordinates + " coordinates",
      ),
      stage,
      toolbar,
      slider,
      when,
      picked,
    );
    center();
    disposeMotion = () => {
      stop();
      view.dispose();
    };
  }

  function contacts(panel, r) {
    const n = r.labels.length;
    const canvas = node("canvas", "", "contact-grid");
    canvas.width = canvas.height = 1000;
    canvas.tabIndex = 0;
    canvas.setAttribute("role", "img");
    canvas.setAttribute(
      "aria-label",
      "Cα contact map. Use arrows to inspect row and column, or use the selectors below.",
    );
    const ctx = canvas.getContext("2d");
    const start = 70,
      side = 906,
      width = side / n;
    const tick = (i) => start + (i + 0.5) * width;
    const base = node("canvas");
    base.width = base.height = 1000;
    const g = base.getContext("2d");
    g.textAlign = "center";
    g.textBaseline = "middle";
    g.font = "26px system-ui";
    const step = Math.ceil(n / 10);
    for (let i = 0; i < n; i++) {
      if (i % step === 0) {
        g.fillStyle = "#405268";
        g.fillText(i + 1, tick(i), 36);
        g.fillText(i + 1, 32, tick(i));
      }
      for (let j = 0; j < n; j++) {
        const fraction = r.counts[i][j] / r.frames;
        g.fillStyle =
          i === j
            ? "#bcc9d8"
            : "rgb(" +
              [243 - 238 * fraction, 247 - 146 * fraction, 250 - 149 * fraction].join(",") +
              ")";
        g.fillRect(start + j * width, start + i * width, width + 0.4, width + 0.4);
      }
    }
    const selectors = node("div", "", "contact-select");
    function make(label) {
      const choice = node("select");
      choice.setAttribute("aria-label", label);
      r.labels.forEach((v, i) => choice.add(new Option(i + 1 + " · " + v, i)));
      choice.onchange = draw;
      selectors.append(choice);
      return choice;
    }
    const row = make("Row residue"),
      col = make("Column residue");
    const info = node("output");
    function draw() {
      const i = row.selectedIndex,
        j = col.selectedIndex;
      ctx.drawImage(base, 0, 0);
      ctx.strokeStyle = "#b95618";
      ctx.lineWidth = 2;
      ctx.beginPath();
      ctx.moveTo(start, tick(i));
      ctx.lineTo(start + side, tick(i));
      ctx.moveTo(tick(j), start);
      ctx.lineTo(tick(j), start + side);
      ctx.stroke();
      const size = Math.max(15, width);
      ctx.lineWidth = 4;
      ctx.strokeRect(tick(j) - size / 2, tick(i) - size / 2, size, size);
      const k = r.counts[i][j];
      info.textContent =
        r.labels[i] +
        " × " +
        r.labels[j] +
        " · " +
        (i === j
          ? "Self pair excluded"
          : k +
            " / " +
            r.frames +
            " frames · " +
            fmt(+((100 * k) / r.frames).toFixed(2)) +
            "%");
    }
    function pick(i, j) {
      const clamp = (x) => Math.min(n - 1, Math.max(0, x));
      row.selectedIndex = clamp(i);
      col.selectedIndex = clamp(j);
      draw();
    }
    canvas.onclick = (e) => {
      const rect = canvas.getBoundingClientRect();
      pick(
        Math.floor((((e.clientY - rect.top) * 1000) / rect.height - start) / width),
        Math.floor((((e.clientX - rect.left) * 1000) / rect.width - start) / width),
      );
    };
    canvas.onkeydown = (e) => {
      const delta = {
        ArrowLeft: [0, -1],
        ArrowRight: [0, 1],
        ArrowUp: [-1, 0],
        ArrowDown: [1, 0],
      }[e.key];
      if (!delta) return;
      e.preventDefault();
      pick(row.selectedIndex + delta[0], col.selectedIndex + delta[1]);
    };
    const legend = node("div", "", "contact-legend");
    legend.append(node("span", "0%"), node("i"), node("span", "100%"));
    panel.append(
      node(
        "small",
        "Both axes use residue order in the file. Select a cell or use the arrow keys.",
      ),
      canvas,
      legend,
      selectors,
      info,
    );
    pick(0, 1);
  }

  function csv(r) {
    const lines = [];
    if (r.metric === "viewer") {
      lines.push("frame,step,time_ps,atom_id,x_nm,y_nm,z_nm");
      r.positions_nm.forEach((frame, i) =>
        frame.forEach((p, j) =>
          lines.push([i, r.steps[i], r.times_ps[i], r.atom_ids[j], ...p].join(",")),
        ),
      );
    } else if (r.metric === "contact_map") {
      lines.push("row,column,ca_serial_a,ca_serial_b,cutoff_nm,contacts,frames,occupancy");
      r.counts.forEach((row, i) =>
        row.forEach((count, j) => {
          if (i < j)
            lines.push(
              [
                i + 1,
                j + 1,
                r.atom_ids[i],
                r.atom_ids[j],
                r.cutoff_nm,
                count,
                r.frames,
                count / r.frames,
              ].join(","),
            );
        }),
      );
    } else {
      lines.push("frame,step,time_ps,donor,hydrogen,acceptor,DA_nm,DHA_deg,present");
      r.values.forEach((v, i) =>
        lines.push(
          [
            i,
            r.steps[i],
            r.times_ps[i],
            ...r.atom_ids,
            v,
            r.angles_deg[i],
            +r.present[i],
          ].join(","),
        ),
      );
    }
    return lines.join("\r\n") + "\r\n";
  }
  return { movie, contacts, csv };
})();
