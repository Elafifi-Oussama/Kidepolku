"use strict";

// Only compare quantities whose meaning and units are present in both records.
const StudioComparison = (() => {
  const sha = (s) => typeof s === "string" && /^[0-9a-f]{64}$/.test(s);
  function check(condition, message) {
    if (!condition) throw Error(message);
  }
  function same(x, y) {
    if (x === y) return true;
    if (!x || !y || typeof x !== "object" || typeof y !== "object") return false;
    return (
      Array.isArray(x) === Array.isArray(y) &&
      Object.keys(x).length === Object.keys(y).length &&
      Object.keys(x).every((key) => Object.hasOwn(y, key) && same(x[key], y[key]))
    );
  }
  function vectors(rows, n) {
    return (
      Array.isArray(rows) &&
      rows.length === n &&
      rows.every((v) => Array.isArray(v) && v.length === 3 && v.every(Number.isFinite))
    );
  }
  function model(p, geometry, settings) {
    return (
      p?.method === settings.method &&
      p.basis === settings.basis &&
      p.charge_number === 0 &&
      p.multiplicity === 1 &&
      same(
        p.coordinates_nm,
        geometry.symbols.map((s, i) => [s, geometry.points[i]]),
      )
    );
  }
  function validate(job) {
    const { settings: s, provenance: v, request: q, results: r } = job;
    check(
      typeof job.id === "string" &&
        /^[a-f0-9]{16}$/.test(job.id) &&
        s &&
        q?.geometry &&
        q.identity &&
        r &&
        v &&
        same(q.settings, s),
      "Missing or inconsistent Studio record. Check the original calculation.",
    );
    const point = s.kind === "point";
    check(
      point || ["frequencies", "infrared"].includes(s.kind),
      "Choose two single points or two harmonic calculations. Dynamics and optimization alone are outside this comparison.",
    );
    check(
      s.method === "RHF" &&
        ["STO-3G", "6-31G"].includes(s.basis) &&
        (["PySCF", "Psi4"].includes(s.engine) || (point && s.engine === "NWChem")),
      "Choose RHF with STO-3G or 6-31G in PySCF or Psi4. NWChem is supported for single points only.",
    );
    const g = q.geometry;
    check(
      sha(g.sha256) &&
        Array.isArray(g.symbols) &&
        g.symbols.length >= 2 &&
        g.symbols.length <= 64 &&
        g.symbols.every((x) => typeof x === "string" && /^[A-Z][a-z]?$/.test(x)) &&
        vectors(g.points, g.symbols.length) &&
        Array.isArray(g.bonds) &&
        (job.cid === null ||
          (Number.isSafeInteger(job.cid) && job.cid > 0 && q.identity.cid === job.cid)),
      "Check the input coordinates, atom labels and compound identity.",
    );
    check(
      v.engine === s.engine &&
        typeof v.version === "string" &&
        v.version &&
        v.converged === true &&
        sha(v.study_sha256) &&
        model(v.parameters, g, s),
      "Both records need converged neutral singlet calculations with matching input and model evidence.",
    );
    return point;
  }
  function row(label, a, b) {
    const difference = b - a;
    check(Number.isFinite(difference), "Difference is outside the supported numeric range.");
    return { label, a, b, difference };
  }
  function pointValues(job) {
    const {
      results: r,
      provenance: v,
      request: { geometry: g },
    } = job;
    // Early Studio records lack energy_kind. Require explicit physical evidence even then.
    check(
      (r.energy_kind === undefined || r.energy_kind === "total_energy") &&
        Number.isFinite(r.energy) &&
        v.energy_kJ_mol === r.energy &&
        vectors(r.forces, g.symbols.length) &&
        same(v.forces_kJ_mol_nm, r.forces) &&
        v.force_convention === "negative total energy gradient in input atom order" &&
        same(
          v.atom_maps,
          g.symbols.map((_, i) => i + 1),
        ),
      "Total energy, force units, sign or input atom order could not be verified.",
    );
    return r;
  }
  function modes(job) {
    const {
      results: r,
      settings: s,
      provenance: v,
      request: { geometry: g },
    } = job;
    const f = v.frequencies,
      opt = r.optimized,
      n = g.symbols.length;
    check(
      f &&
        f.engine === s.engine &&
        f.version === v.version &&
        sha(v.final_study_sha256) &&
        f.study_sha256 === v.final_study_sha256 &&
        sha(opt?.sha256) &&
        same(opt.symbols, g.symbols) &&
        vectors(opt.points, n) &&
        model(f.parameters, opt, s),
      "Check the optimization and frequency records for the same final structure and model.",
    );
    check(
      typeof f.linear === "boolean" &&
        f.linear === r.linear &&
        f.rigid_modes === (f.linear ? 5 : 6) &&
        Array.isArray(f.masses_g_per_mol) &&
        f.masses_g_per_mol.length === n &&
        f.masses_g_per_mol.every((x) => Number.isFinite(x) && x > 0) &&
        Number.isFinite(f.displacement_bohr) &&
        f.displacement_bohr > 0 &&
        f.method ===
          "central gradient differences, symmetric mass-weighted Hessian, rigid motion projection" &&
        Array.isArray(r.wavenumbers) &&
        r.wavenumbers.length === 3 * n - f.rigid_modes &&
        same(r.wavenumbers, f.wavenumbers_cm_inverse),
      "The harmonic model, masses, mode count or wavenumber evidence is incomplete.",
    );
    check(
      same(r.warnings, []) &&
        same(f.warnings, []) &&
        same(r.imaginary, []) &&
        same(f.imaginary_modes, []) &&
        r.wavenumbers.every((x, i, w) => Number.isFinite(x) && x > 0 && (!i || x >= w[i - 1])),
      "Inspect each spectrum first. This comparison needs positive, ordered modes without warnings.",
    );
    return f;
  }
  function source(job) {
    const { id, settings: s, provenance: v, results: r } = job;
    return {
      id,
      engine: s.engine,
      version: v.version,
      task: s.kind,
      method: s.method,
      basis: s.basis,
      study_sha256: v.study_sha256,
      optimized_geometry_sha256: r.optimized?.sha256 ?? null,
    };
  }
  function compare(a, b) {
    const point = validate(a);
    check(validate(b) === point, "Do not mix single points and harmonic calculations.");
    check(a.id !== b.id, "Select two different runs.");
    const g = a.request.geometry;
    check(
      a.cid === b.cid &&
        same(a.request.identity, b.request.identity) &&
        same(g, b.request.geometry),
      "Use the same source, starting geometry, connectivity and atom order. A shared name is insufficient.",
    );
    const report = {
      format: "kidepolku.comparison.v1",
      direction: "B minus A",
      a: source(a),
      b: source(b),
      cid: a.cid,
      atoms: g.symbols.length,
      input_geometry_sha256: g.sha256,
      charge: 0,
      multiplicity: 1,
      kind: point ? "point" : "harmonic",
    };
    if (point) {
      check(
        a.settings.basis === b.settings.basis &&
          a.provenance.study_sha256 === b.provenance.study_sha256,
        "Single points must have the same model, basis and study fingerprint.",
      );
      const x = pointValues(a),
        y = pointValues(b);
      const forces = x.forces.flatMap((v, i) =>
        v.map((value, k) =>
          row(g.symbols[i] + (i + 1) + " · " + "xyz"[k], value, y.forces[i][k]),
        ),
      );
      const changes = forces.map((r) => r.difference);
      const rms = Math.hypot(...changes.map((x) => x / Math.sqrt(changes.length)));
      check(Number.isFinite(rms), "Force RMS difference is out of range.");
      return {
        ...report,
        energy: row("Total energy", x.energy, y.energy),
        energy_unit: "kJ/mol",
        rows: forces,
        unit: "kJ/mol/nm",
        rms_component: rms,
        largest_absolute: Math.max(...changes.map(Math.abs)),
        interpretation:
          "Signed Cartesian forces in input atom order. Agreement at one geometry cannot establish accuracy or equivalence for other molecules.",
      };
    }
    const x = modes(a),
      y = modes(b);
    check(
      x.linear === y.linear &&
        same(x.masses_g_per_mol, y.masses_g_per_mol) &&
        x.displacement_bohr === y.displacement_bohr,
      "Use matching masses, displacement and rigid-mode counts.",
    );
    const rows = x.wavenumbers_cm_inverse.map((value, i) =>
      row("Rank " + (i + 1), value, y.wavenumbers_cm_inverse[i]),
    );
    return {
      ...report,
      rows,
      unit: "cm⁻¹",
      masses_g_per_mol: x.masses_g_per_mol,
      displacement_bohr: x.displacement_bohr,
      largest_absolute: Math.max(...rows.map((r) => Math.abs(r.difference))),
      interpretation:
        "Unscaled harmonic wavenumbers in ascending order after separate optimizations. Rank does not establish mode identity. Basis, geometry and engine can all affect shifts. No IR intensities or experimental assignments are compared.",
    };
  }
  function csv(report) {
    const lines = ["run_a,run_b,quantity,unit,a,b,b_minus_a"];
    function add(item, unit) {
      lines.push(
        [report.a.id, report.b.id, item.label, unit, item.a, item.b, item.difference].join(","),
      );
    }
    if (report.energy) add(report.energy, report.energy_unit);
    for (const entry of report.rows) add(entry, report.unit);
    return lines.join("\r\n") + "\r\n";
  }
  return { compare, csv };
})();
if (typeof module !== "undefined") module.exports = StudioComparison;
