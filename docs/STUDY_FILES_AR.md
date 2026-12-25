# ملفات الدراسة · [English](STUDY_FILES.md)

ملف الدراسة نص قصير. الكلمات نفسها تعمل مع كل المحركات المدعومة، وفي Python،
وفي الملفات التي يحفظها Studio.

```bash
kidepolku new fluid argon.study
kidepolku run argon.study --check
kidepolku run argon.study --engine GROMACS
kidepolku run argon.study --engine all
kidepolku run argon.study --set temperature="90 K"
```

- كل قيمة معها وحدتها. الكلمة الخاطئة توقف الدراسة مع اقتراح التصحيح.
- الأمر `--check` يعرض كل القيم الافتراضية قبل أي حساب.
- كل تشغيل يُحفظ في مجلد جديد مرقم، ولا يُستبدل أي ملف.

للتشغيل على Slurm:

```bash
kidepolku job argon.study --account project_2001234 --setup "source $HOME/kp/bin/activate"
sbatch argon.sbatch
```

الحدود الحالية: السائل هو الأرغون فقط في صندوق ثابت (NVE أو NVT). لا يوجد NPT
ولا مخاليط. يحتاج GROMACS إلى نسخة `gmx` وليس `gmx_mpi`. لم يُختبر ملف Slurm على Roihu.
