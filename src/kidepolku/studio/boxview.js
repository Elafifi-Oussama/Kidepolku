"use strict";

// The saved structures of a run, as spheres and sticks in their periodic box.
const StudioBox = (() => {
  const t = (text, ...values) => StudioText.t(text, ...values);

  function edges(viewer, [a, b, c]) {
    const p = (x, y, z) => ({ x: x * a, y: y * b, z: z * c });
    for (const [s, e] of [[[0, 0, 0], [1, 0, 0]], [[0, 0, 0], [0, 1, 0]], [[0, 0, 0], [0, 0, 1]],
      [[1, 0, 0], [1, 1, 0]], [[1, 0, 0], [1, 0, 1]], [[0, 1, 0], [1, 1, 0]], [[0, 1, 0], [0, 1, 1]],
      [[0, 0, 1], [1, 0, 1]], [[0, 0, 1], [0, 1, 1]], [[1, 1, 0], [1, 1, 1]], [[1, 0, 1], [1, 1, 1]],
      [[0, 1, 1], [1, 1, 1]]])
      viewer.addLine({ start: p(...s), end: p(...e), color: "#8fa3b3" });
  }

  async function mount(out, study, engine) {
    out.replaceChildren(node("p", t("Loading…")));
    let data;
    try { data = await api("tools-frames", { study, engine }); }
    catch (e) { out.replaceChildren(node("div", e.message, "error raw")); return; }
    const glass = node("div", "", "box-glass");
    glass.tabIndex = 0;
    glass.setAttribute("role", "img");
    glass.setAttribute("aria-label", t("Box of {0} atoms. Drag to rotate, scroll to zoom.", data.atoms));
    const bar = node("div", "", "box-bar");
    const play = btn("Play", () => (timer ? pause() : start()));
    const slide = node("input");
    Object.assign(slide, { type: "range", min: 0, max: data.frames.length - 1, value: 0 });
    slide.setAttribute("aria-label", t("Saved structure"));
    const clock = node("span", data.times[0], "raw");
    clock.dir = "ltr";
    bar.append(play, slide, clock);
    out.replaceChildren(glass, bar);
    let viewer, timer = 0, first = true;
    try {
      viewer = (window.$3Dmol || window["3Dmol"]).createViewer(glass, { backgroundColor: "white", antialias: true });
    } catch {
      out.replaceChildren(node("p", t("This browser cannot show 3D.")));
      return;
    }
    const many = data.atoms > 1500;
    function draw(i) {
      if (!glass.isConnected) { pause(); return; }
      viewer.removeAllModels();
      viewer.removeAllShapes();
      viewer.addModel(data.frames[i], "xyz");
      viewer.setStyle({}, many ? { line: {}, sphere: { scale: 0.16 } }
        : { stick: { radius: 0.1 }, sphere: { scale: 0.22 } });
      edges(viewer, data.box[i]);
      if (first) { viewer.zoomTo(); viewer.rotate(18, "y"); viewer.rotate(12, "x"); first = false; }
      viewer.render();
      clock.textContent = data.times[i];
      slide.value = i;
    }
    function pause() { clearInterval(timer); timer = 0; play.textContent = t("Play"); }
    function start() {
      play.textContent = t("Pause");
      timer = setInterval(() => draw((Number(slide.value) + 1) % data.frames.length), 160);
    }
    slide.oninput = () => { pause(); draw(Number(slide.value)); };
    draw(0);
    if (data.frames.length < 2) bar.hidden = true;
  }

  // One structure that stands still: a ribbon for a protein, sticks for a small molecule.
  // The viewer is kept, because a browser allows only a few of them on one page.
  function still(out, label) {
    const glass = node("div", "", "box-glass");
    glass.tabIndex = 0;
    glass.setAttribute("role", "img");
    glass.setAttribute("aria-label", label + ". " + t("Drag to rotate, scroll to zoom."));
    out.replaceChildren(glass);
    // The whole structure stays visible in a narrow glass too.
    const fit = () => {
      viewer.zoomTo();
      viewer.zoom(0.88 * Math.min(1, glass.clientWidth / Math.max(1, glass.clientHeight)));
      viewer.render();
    };
    let viewer = null, shown = "", hidden = !glass.clientWidth;
    const observer = new ResizeObserver(() => {
      if (!viewer || !glass.clientWidth) return;
      viewer.resize();
      // Drawn while its page was hidden, so it has never been fitted.
      if (hidden) { fit(); hidden = false; }
    });
    function show(view) {
      if (view.text === shown) return;
      shown = view.text;
      glass.hidden = !view.text;
      if (!view.text) return;
      try {
        viewer ||= (window.$3Dmol || window["3Dmol"]).createViewer(glass, { backgroundColor: "white", antialias: true });
        viewer.removeAllModels();
        const model = viewer.addModel(view.text.split(/^ENDMDL/m, 1)[0], view.format);
        const ribbon = view.format === "pdb" && model.selectedAtoms({ atom: "CA" }).length > 3;
        model.setStyle({}, ribbon ? { cartoon: { color: "spectrum", arrows: true } }
          : { stick: { radius: 0.12 }, sphere: { scale: 0.24 } });
        fit();
        observer.observe(glass);
      } catch { out.replaceChildren(node("p", t("This browser cannot show 3D."))); }
    }
    return { show, end() { observer.disconnect(); viewer?.destroy?.(); viewer = null; } };
  }
  return { mount, still };
})();
