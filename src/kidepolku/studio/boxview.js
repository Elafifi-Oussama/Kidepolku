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
  return { mount };
})();
