# Input review | First pass

Use your usual review process. These are excerpts from proposed settings, not executable scripts. Treat each as independent. Tell the facilitator what you would keep or change and why. Use only these public examples. Do not submit a job.

| Card | Proposed specification |
| --- | --- |
| 04 | Fixed-volume 85 K argon benchmark. Native LAMMPS settings include `units real` and `timestep 100`. The chosen structure and interactions are unchanged from the supplied model |
| 08 | A setup report describes 1,000 water molecules in a cube of side 3.1 nm. The report lists 33.567 molecules/nm³ from the specified inputs. No job was launched |
| 02 | In a periodic box from 0 to 22 Å on x, two atoms have coordinates (0.1, 10, 10) Å and (21.9, 10, 10) Å. The minimum accepted intersite distance is 0.5 Å |
| 07 | Study A with seed 42 registers its own calculated N/V. The statement about A points to the equal N/V result object from study B with seed 43. The studies are maintained separately |
| 01 | A preprocessing expression passed to a batch workflow sets the final cutoff to `0.85 nm + 2 fs` |
| 05 | A periodic cell intended to be neutral contains eight identical sites. The proposed charge column contains +0.1 e for each site. No other sites are present |
| 03 | A Slurm wrapper requests new Gaussian initial velocities. It chooses the engine seed at launch and keeps neither the chosen value nor the generated input or log. The study must be repeatable |
| 06 | A fixed-particle-number study at 85 K and 1 bar requests a variable box via Kidepolku 0.2.0's local LAMMPS adapter. The researcher plans to rely on that adapter for the run |

For each card, name any concern, its consequence and what you would do next. If you see no concern, say so. No personal examples are needed.
