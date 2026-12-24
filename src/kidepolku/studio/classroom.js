"use strict";

// Pure calculations and versioned, local file contracts for Classroom.
const Classroom = (() => {
  // 1UBQ chain A, Cα positions in Å, residue numbers 1–76 in order.
  // Vijay-Kumar, Bugg & Cook, PDB 1UBQ (CC0). See docs/CLASSROOM.md.
  const alpha = [
    ["MET", 26.266, 25.413, 2.842],
    ["GLN", 26.85, 29.021, 3.898],
    ["ILE", 26.235, 30.058, 7.497],
    ["PHE", 26.772, 33.436, 9.197],
    ["VAL", 28.605, 33.965, 12.503],
    ["LYS", 27.691, 37.315, 14.143],
    ["THR", 30.225, 38.643, 16.662],
    ["LEU", 29.607, 41.18, 19.467],
    ["THR", 31.422, 43.94, 17.553],
    ["GLY", 28.978, 43.96, 14.678],
    ["LYS", 31.191, 42.012, 12.331],
    ["THR", 29.542, 39.02, 10.653],
    ["ILE", 31.72, 36.289, 9.176],
    ["THR", 30.505, 33.884, 6.512],
    ["LEU", 31.677, 30.275, 6.639],
    ["GLU", 31.22, 27.341, 4.275],
    ["VAL", 30.288, 24.245, 6.193],
    ["GLU", 28.468, 20.94, 5.98],
    ["PRO", 25.829, 19.825, 8.494],
    ["SER", 28.054, 16.835, 9.21],
    ["ASP", 30.796, 19.083, 10.566],
    ["THR", 31.398, 19.064, 14.286],
    ["ILE", 31.288, 22.201, 16.417],
    ["GLU", 35.031, 21.722, 17.069],
    ["ASN", 35.59, 21.945, 13.302],
    ["VAL", 33.533, 25.097, 12.978],
    ["LYS", 35.596, 26.715, 15.736],
    ["ALA", 38.794, 25.761, 13.88],
    ["LYS", 37.471, 27.391, 10.668],
    ["ILE", 36.731, 30.57, 12.645],
    ["GLN", 40.269, 30.508, 14.115],
    ["ASP", 41.718, 30.022, 10.643],
    ["LYS", 39.808, 32.994, 9.233],
    ["GLU", 39.676, 35.547, 12.072],
    ["GLY", 42.345, 34.269, 14.431],
    ["ILE", 40.226, 33.716, 17.509],
    ["PRO", 41.461, 30.751, 19.594],
    ["PRO", 38.817, 28.02, 19.889],
    ["ASP", 39.063, 28.063, 23.695],
    ["GLN", 37.738, 31.637, 23.712],
    ["GLN", 34.738, 30.875, 21.473],
    ["ARG", 31.2, 30.329, 22.78],
    ["LEU", 28.762, 29.573, 19.906],
    ["ILE", 25.034, 30.17, 20.401],
    ["PHE", 22.126, 29.062, 18.183],
    ["ALA", 18.443, 29.143, 19.083],
    ["GLY", 19.399, 29.894, 22.655],
    ["LYS", 21.55, 26.796, 23.133],
    ["GLN", 25.349, 26.872, 23.643],
    ["LEU", 26.826, 24.521, 21.012],
    ["GLU", 29.015, 21.657, 22.288],
    ["ASP", 32.262, 20.67, 20.514],
    ["GLY", 31.568, 16.962, 19.825],
    ["ARG", 28.108, 17.439, 18.276],
    ["THR", 27.574, 18.192, 14.563],
    ["LEU", 25.594, 21.109, 13.072],
    ["SER", 22.924, 18.583, 12.025],
    ["ASP", 22.418, 17.638, 15.693],
    ["TYR", 21.079, 21.149, 16.251],
    ["ASN", 19.065, 21.352, 12.999],
    ["ILE", 21.184, 24.263, 11.69],
    ["GLN", 20.081, 24.773, 8.033],
    ["LYS", 21.656, 26.847, 5.24],
    ["GLU", 21.907, 30.563, 5.881],
    ["SER", 21.419, 30.253, 9.62],
    ["THR", 23.212, 32.762, 11.891],
    ["LEU", 25.149, 31.609, 14.98],
    ["HIS", 26.179, 34.127, 17.65],
    ["LEU", 29.801, 34.145, 18.829],
    ["VAL", 30.479, 35.369, 22.374],
    ["LEU", 34.145, 35.472, 23.481],
    ["ARG", 35.161, 34.174, 26.896],
    ["LEU", 38.668, 35.502, 27.68],
    ["ARG", 40.873, 33.802, 30.253],
    ["GLY", 41.845, 36.55, 32.686],
    ["GLY", 40.373, 39.813, 33.944],
  ];

  const topics = {
    protein: {
      title: "Protein structure",
      tag: "Ubiquitin · 1UBQ",
      settings: ["0.8 nm", "0.6 nm", "1.0 nm"],
      setting: "Cα contact threshold",
      prompt:
        "What additional evidence would let you estimate how often this contact occurs in solution?",
      cue: "Look for a justified distance rule, a representative trajectory and an explanation of correlated frames.",
    },
    spectrum: {
      title: "Quantum chemistry",
      tag: "Water · Vibrations",
      settings: ["STO-3G → 6-31G", "6-31G → STO-3G"],
      setting: "RHF basis change",
      prompt:
        "How would you test whether the basis or the change in optimized geometry explains the shift?",
      cue: "Look for separate controls for basis and geometry, a stationary-point check and care matching modes.",
    },
    motion: {
      title: "Molecular dynamics",
      tag: "Periodic boundaries",
      settings: ["2 fs", "1 fs", "0.5 fs"],
      setting: "Integration timestep",
      prompt:
        "Why could a wrapped trajectory give the wrong displacement? Explain how you would check an ambiguous crossing.",
      cue: "Look for a consistent box convention, reliable image flags and a sampling interval short enough to follow the particle.",
    },
    liquid: {
      title: "Liquid physics",
      tag: "Argon · Pair potential",
      settings: ["2.5 σ", "2.0 σ", "3.0 σ"],
      setting: "Shifted cutoff",
      prompt:
        "If you change the cutoff, what happens to energy and force at the same separation inside both cutoffs?",
      cue: "Look for a constant energy offset, the unchanged derivative inside the cutoff and a distinction between energy and force shifting.",
    },
  };
  const labels = ["Calculation 1", "Calculation 2", "Interpretation", "Written reasoning"];

  // Pair non-neighbouring residues on either side of the assigned threshold.
  // Residues 73–76 have reduced occupancy and are shown only for context.
  function protein(slot, setting) {
    const limit = parseFloat(setting);
    const candidates = [];
    for (let i = 0; i < 72; i++) {
      for (let j = i + 5; j < 72; j++) {
        const a = alpha[i],
          b = alpha[j];
        const d = Math.hypot(a[1] - b[1], a[2] - b[2], a[3] - b[3]) / 10;
        if (
          Math.abs(d - limit) > 0.015 &&
          Math.abs(d - limit) < 0.35 &&
          d < limit === (slot % 2 === 1)
        )
          candidates.push({ i, j, d });
      }
    }
    const { i, j, d } = candidates[Math.floor((slot - 1) / 2)];
    const name = (k) => alpha[k][0] + (k + 1);
    const xyz = (k) =>
      name(k) +
      "  (" +
      alpha[k]
        .slice(1)
        .map((x) => x.toFixed(3))
        .join(", ") +
      ") Å";
    return {
      heading: "Do these two residues make contact?",
      source: "PDB 1UBQ · Chain A · Experimental Cα coordinates",
      context:
        "Measure from " +
        name(i) +
        " to " +
        name(j) +
        ". Use Euclidean distance. Count a contact only when the separation is below " +
        setting +
        ".",
      data: [xyz(i), xyz(j)],
      plot: { pair: [i, j] },
      numeric: [
        ["Cα separation", "nm", d, "Divide the distance in Å by 10."],
        [
          "Sequence separation |j − i|",
          "residues",
          j - i,
          "Subtract the smaller residue number from the larger.",
        ],
      ],
      question: "What does this structure show?",
      options: [
        "A contact in this structure only.",
        "No contact by the assigned rule in this structure.",
        "A permanent bond in solution.",
      ],
      key: d < limit ? 0 : 1,
      why:
        "The measured distance is " +
        (d < limit ? "below" : "above") +
        " the threshold. A single structure cannot establish persistence.",
    };
  }

  // Named water frequencies from docs/VIBRATIONS.md, ordered by wavenumber.
  const waterBands = {
    "STO-3G": [2170.046, 4140.006, 4391.069],
    "6-31G": [1737.007, 3988.5, 4145.432],
  };
  function spectrum(slot, setting) {
    const [first, second] = setting.split(" → ").map((name) => waterBands[name]);
    const rank = (slot - 1) % 3,
      count = 1 + Math.floor((slot - 1) / 3);
    return {
      heading: "How much does the spectrum shift?",
      source: "Water · PySCF RHF · Unscaled harmonic wavenumbers",
      context:
        "Compare rank " +
        (rank + 1) +
        " in increasing wavenumber order after reoptimization. For the workload, plan " +
        count +
        " separate water frequency calculation" +
        (count === 1 ? "" : "s") +
        " at the second basis only, using 6N displaced gradients per geometry of N atoms.",
      data: setting
        .split(" → ")
        .map(
          (label, i) =>
            label + " · " + [first, second][i].map((x) => x.toFixed(3)).join(" / ") + " cm⁻¹",
        ),
      plot: { first, second, rank },
      numeric: [
        [
          "Signed change, second − first",
          "cm⁻¹",
          second[rank] - first[rank],
          "Subtract the first line position from the second at the assigned rank.",
        ],
        [
          "Additional displaced gradients",
          "evaluations",
          18 * count,
          "Each water geometry needs 6 × 3 gradients after optimization.",
        ],
      ],
      question: "What does this shift establish?",
      options: [
        "The higher wavenumber must be more accurate.",
        "The second basis matches experiment.",
        "The predicted line positions depend on the calculation setup.",
      ],
      key: 2,
      why: "Both the basis and optimized geometry can affect line positions. Rank alone does not confirm mode identity.",
    };
  }

  function motion(slot, setting) {
    const length = 4,
      sign = slot % 2 ? 1 : -1;
    const every = 50 + 5 * (slot - 1),
      dt = parseFloat(setting);
    const start = sign > 0 ? 3.9 : 0.1;
    const frames = Array.from({ length: 5 }, (_, i) => {
      const x = start + sign * (0.12 + 0.01 * (slot - 1)) * i;
      const flag = Math.floor(x / length);
      return { step: every * i, x: Number((x - length * flag).toFixed(2)), flag };
    });
    const last = frames[4];
    return {
      heading: "Follow an atom across the box",
      source: "Constructed path · Fixed orthorhombic box",
      context:
        "The x edge is 4 nm. An image flag counts signed boundary crossings. Samples are " +
        every +
        " steps apart with a " +
        setting +
        " timestep. Use the first and last samples.",
      data: frames.map(
        (f) => "Step " + f.step + " · x = " + f.x.toFixed(2) + " nm · image " + f.flag,
      ),
      plot: { frames },
      numeric: [
        [
          "Signed continuous displacement",
          "nm",
          last.x + length * last.flag - start,
          "Compute x + 4 × image for both endpoints, then subtract.",
        ],
        [
          "Elapsed time",
          "ps",
          (last.step * dt) / 1000,
          "Four intervals separate five samples. Convert fs to ps.",
        ],
      ],
      question: "What would you do with a step of exactly half the box and no image history?",
      options: [
        "Assume positive motion.",
        "Request more information before unwrapping.",
        "Treat the step as zero.",
      ],
      key: 1,
      why: "The two directions have equal minimum-image length. Without reliable evidence, choosing one would be a guess.",
    };
  }

  function liquid(slot, setting) {
    const sigma = 0.3405,
      epsilon = 0.996,
      ratio = 1 + (slot - 1) * 0.025,
      cut = parseFloat(setting);
    const energy = (x) => 4 * epsilon * (x ** -12 - x ** -6);
    const minimum = 2 ** (1 / 6);
    return {
      heading: "Explore the argon pair interaction",
      source: "Classical 12–6 Lennard-Jones · Argon teaching model",
      context:
        "Evaluate r = " +
        ratio.toFixed(3) +
        " σ with σ = 0.3405 nm and ε = 0.996 kJ/mol. Use an energy shift at " +
        setting +
        ". Positive radial force increases separation.",
      data: ["U(x) = 4ε (x⁻¹² − x⁻⁶), with x = r / σ", "Ushift = U(x) − U(rc / σ) for r < rc"],
      plot: {
        cut,
        ratio,
        curve: Array.from({ length: 201 }, (_, i) => {
          const x = 0.98 + ((cut - 0.98) * i) / 200;
          return [x, energy(x) - energy(cut)];
        }),
      },
      numeric: [
        ["Pair separation", "nm", ratio * sigma, "Multiply the assigned ratio by σ."],
        [
          "Shifted pair energy",
          "kJ/mol",
          energy(ratio) - energy(cut),
          "Subtract the unshifted cutoff energy. Keep full precision until the end.",
        ],
      ],
      question: "What is the direction of the radial force at the assigned distance?",
      options: ["Attractive", "Repulsive", "Zero everywhere below the cutoff"],
      key: ratio < minimum ? 1 : 0,
      why: "The force changes sign at 2¹ᐟ⁶ σ ≈ 1.12246 σ. An energy shift leaves the slope unchanged inside the cutoff.",
    };
  }

  const generators = { protein, spectrum, motion, liquid };
  const assignmentType = "kidepolku-classroom-v1",
    submissionType = "kidepolku-response-v1";
  function shape(obj, keys) {
    if (
      !obj ||
      typeof obj !== "object" ||
      Array.isArray(obj) ||
      Object.keys(obj).length !== keys.length ||
      !keys.every((k) => Object.hasOwn(obj, k))
    )
      throw Error("Unexpected file fields. Use an original Classroom v1 file.");
  }
  function textField(s, limit) {
    return (
      typeof s === "string" &&
      s.trim().length > 0 &&
      s.length <= limit &&
      !/[\x00-\x08\x0b-\x1f\x7f\u202a-\u202e\u2066-\u2069]/.test(s)
    );
  }
  function validate(a) {
    shape(a, ["format", "id", "topic", "setting", "size", "prompt"]);
    if (
      a.format !== assignmentType ||
      typeof a.id !== "string" ||
      !/^[a-f0-9]{24}$/.test(a.id) ||
      typeof a.topic !== "string" ||
      !Object.hasOwn(topics, a.topic) ||
      !topics[a.topic].settings.includes(a.setting) ||
      !Number.isInteger(a.size) ||
      a.size < 1 ||
      a.size > 30 ||
      !textField(a.prompt, 500)
    )
      throw Error("Invalid assignment. Check the version, subject and class size (1–30).");
    return a;
  }
  function create(topic, setting, size, prompt) {
    const id = Array.from(crypto.getRandomValues(new Uint8Array(12)), (x) =>
      x.toString(16).padStart(2, "0"),
    ).join("");
    return validate({ format: assignmentType, id, topic, setting, size, prompt });
  }
  function exercise(a, slot) {
    validate(a);
    if (!Number.isInteger(slot) || slot < 1 || slot > a.size)
      throw Error("Choose a variant number from 1 to " + a.size + ".");
    const q = generators[a.topic](slot, a.setting);
    // Rotate the choices as well as changing the physical inputs.
    const offset = slot % q.options.length;
    q.options = [...q.options.slice(offset), ...q.options.slice(0, offset)];
    q.key = (q.key - offset + q.options.length) % q.options.length;
    return q;
  }
  function response(a, slot, numbers, choice, reason, roles) {
    return {
      format: submissionType,
      assignment: a,
      variant: slot,
      numbers,
      choice,
      reason,
      roles,
    };
  }
  function check(a, r) {
    validate(a);
    shape(r, ["format", "assignment", "variant", "numbers", "choice", "reason", "roles"]);
    validate(r.assignment);
    if (r.format !== submissionType || Object.keys(a).some((k) => r.assignment[k] !== a[k]))
      throw Error(
        "Response does not match this assignment. Load the original class file first.",
      );
    const q = exercise(a, r.variant);
    if (
      !Array.isArray(r.numbers) ||
      r.numbers.length !== 2 ||
      !r.numbers.every((x) => Number.isFinite(x) && Math.abs(x) <= 1e9) ||
      !Number.isInteger(r.choice) ||
      r.choice < 0 ||
      r.choice >= q.options.length ||
      !textField(r.reason, 1200) ||
      !Array.isArray(r.roles) ||
      r.roles.length !== labels.length ||
      !r.roles.every((x) => typeof x === "string")
    )
      throw Error(
        "Check both numbers, one interpretation and a written explanation (up to 1200 characters).",
      );
    const ai = Learning.disclosure(labels, r.roles, false);
    const checks = q.numeric.map(([, unit, expected], i) => {
      const count = unit === "evaluations" || unit === "residues";
      return Math.abs(r.numbers[i] - expected) <= (count ? 0 : 0.0005000001);
    });
    checks.push(r.choice === q.key);
    return { checks, correct: checks.filter(Boolean).length, ai };
  }
  function collect(a, existing, files) {
    const next = new Map(existing);
    for (const r of files) {
      check(a, r);
      if (next.has(r.variant))
        throw Error("Variant " + r.variant + " is already present. No responses were added.");
      next.set(r.variant, r);
    }
    return next;
  }
  // Private handoffs use distinct formats so drafts cannot count as submissions.
  function draftFile(work) {
    const saved = {
      format: "kidepolku-draft-v1",
      assignment: work.a,
      variant: work.slot,
      numbers: work.numbers,
      choice: work.choice,
      reason: work.reason,
      roles: labels.map((_, i) => work.roles[i] ?? "Undeclared"),
    };
    readDraft(saved);
    return saved;
  }
  function noteText(s) {
    return typeof s === "string" && s.length <= 1200 && (!s.trim() || textField(s, 1200));
  }
  function readDraft(file) {
    shape(file, ["format", "assignment", "variant", "numbers", "choice", "reason", "roles"]);
    const { assignment: a, variant: slot, numbers, choice, reason, roles } = file;
    const q = exercise(a, slot);
    const input = (s) =>
      typeof s === "string" &&
      s.length <= 64 &&
      (s === "" ||
        (/^-?(?:\d+(?:\.\d+)?|\.\d+)(?:[eE][+-]?\d+)?$/.test(s) && Number.isFinite(Number(s))));
    if (
      file.format !== "kidepolku-draft-v1" ||
      !Array.isArray(numbers) ||
      numbers.length !== 2 ||
      !numbers.every(input) ||
      (choice !== "" && !q.options.some((_, i) => choice === String(i))) ||
      !noteText(reason) ||
      !Array.isArray(roles) ||
      roles.length !== labels.length ||
      !roles.every((role) => typeof role === "string")
    )
      throw Error("Invalid draft. Check the original file and number formats.");
    Learning.disclosure(labels, roles, false);
    return { a, slot, numbers, choice, reason, roles };
  }

  function reviewFile(a, responses, notes, selected) {
    const saved = {
      format: "kidepolku-review-v1",
      assignment: a,
      selected,
      entries: Array.from(responses.values(), (response) => ({
        response,
        note: notes.get(response.variant) ?? "",
      })),
    };
    readReview(saved);
    return saved;
  }
  function readReview(file) {
    shape(file, ["format", "assignment", "selected", "entries"]);
    const { assignment: a, selected, entries } = file;
    validate(a);
    if (
      file.format !== "kidepolku-review-v1" ||
      !Array.isArray(entries) ||
      entries.length < 1 ||
      entries.length > a.size
    )
      throw Error("Invalid instructor review file.");
    const notes = new Map();
    const files = entries.map((item) => {
      shape(item, ["response", "note"]);
      if (!noteText(item.note) || !item.response) throw Error("Invalid review entry.");
      notes.set(item.response.variant, item.note);
      return item.response;
    });
    const responses = collect(a, new Map(), files);
    if (!responses.has(selected)) throw Error("Missing selected response.");
    return { a, selected, responses, notes };
  }
  return {
    draftFile,
    readDraft,
    reviewFile,
    readReview,
    topics,
    labels,
    alpha,
    waterBands,
    create,
    validate,
    exercise,
    response,
    check,
    collect,
  };
})();

if (typeof module !== "undefined") module.exports = Classroom;
