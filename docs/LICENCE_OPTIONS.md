# Licence options for Kidepolku

No project licence has been selected or applied. This comparison is practical guidance, not legal advice. Check who owns the work, including any employer or university rights, before distributing it. A public repository alone does not grant a general right to reuse or redistribute the software. Keep the repository private until the owner decides what to permit. For a closed pilot, agree on access and evaluation terms first.

| Option | What downstream users may do | Obligations and trade-offs for a possible product |
| --- | --- | --- |
| [MIT](https://opensource.org/license/mit) | Use, modify, distribute and include the code in commercial or proprietary products | Retain the copyright and permission notice in copies or substantial portions. Short and widely understood. No express patent grant in the licence text |
| [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0) | Incorporate the library into open or proprietary products, with an express contributor patent grant covering qualifying claims | Include the licence on redistribution, preserve relevant notices, mark modified files and carry forward applicable NOTICE attributions. Patent termination terms apply in specified litigation. More administrative detail than MIT |
| [GPL-3.0](https://www.gnu.org/licenses/gpl-3.0.html) | Use, modify, sell and distribute software commercially under strong copyleft conditions | Conveying covered binaries generally requires providing corresponding source under GPL terms. Combined works may also be covered. Internal use and ordinary network access alone generally do not trigger distribution obligations. Decide separately between GPL-3.0-only and GPL-3.0-or-later |

## Recommendation for discussion

Consider **Apache-2.0** if the goal is broad academic adoption with scope for commercial integrations. The express patent terms may help collaborators assess reuse, while permissive redistribution leaves multiple product models available. It also lets others build closed products from the public code. MIT is attractive if simplicity dominates. GPL-3.0 makes more sense if recipients' access to distributed improvements is the priority.

Before release, review contribution rights, data and documentation licensing, journal citation needs and any bundled third-party files. Kidepolku invokes a separately installed LAMMPS executable. No engine binary is included in the source archive. Review LAMMPS and MPI distribution terms separately before shipping a combined installer or container. A licence decision for Kidepolku cannot relicense those projects.
