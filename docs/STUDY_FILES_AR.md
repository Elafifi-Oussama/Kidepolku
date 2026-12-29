# ملفات الدراسة · [English](STUDY_FILES.md)

تشرح هذه الصفحة الموائع البسيطة ونتائج كل تشغيل. للجزيئات والخلائط والمراحل
والطرق الإلكترونية اقرأ [لغة Kidepolku](KIDEPOLKU_LANGUAGE_AR.md).

ملف الدراسة نص قصير. الكلمات نفسها تعمل مع كل المحركات المدعومة، وفي Python،
وفي الملفات التي يحفظها Studio.

```bash
kidepolku new fluid argon.study
kidepolku run argon.study --check
kidepolku run argon.study
kidepolku run argon.study --engine GROMACS
kidepolku run argon.study --engine all
kidepolku run argon.study --set temperature="90 K"
```

```text
study: fluid
substance: argon
density: 1.35 g/cm3
ensemble: NVT
temperature: 85 K
time: 100 ps
engine: all
```

## أنواع الدراسة

| الكلمة | المحركات | ما تحتاجه |
| --- | --- | --- |
| `fluid` | LAMMPS وOpenMM وGROMACS | المادة والكثافة والحرارة والزمن |
| `energy` | المحركات الكمية المدعومة | الجزيء والطريقة |
| `optimize` و`frequencies` و`infrared` | المحركات التي تدعم المهمة | الجزيء والطريقة |
| `solution` | OpenMM وGROMACS | رقم المركب في PubChem |
| `protein` | OpenMM | ملف PDB، ثم `reviewed: yes` بعد المراجعة |

- المواد المتاحة في `fluid`: الأرغون والكريبتون والزينون والميثان والنيون.
- لإعادة سائل منشور اكتب `substance: own` ثم `sigma` و`epsilon` و`mass` و`cutoff`.
- السطر `quantum: Feynman-Hibbs 2` يصحح جهد الزوج، ويعمل على LAMMPS فقط.
- السطر `measure: diffusion` يحسب معامل الانتشار، دون تصحيح لحجم الصندوق.
- النيون يستعمل جدول Hellmann 2021 مع هذا التصحيح، وهو صالح عند 30.26 كلفن فقط.
- الأنظمة المتاحة: `NVE` و`NVT` و`NPT`. يحتاج `NPT` إلى `pressure`.
- كل قيمة معها وحدتها. الكلمة الخاطئة توقف الدراسة مع اقتراح التصحيح.
- يعمل البروتين المحضّر أيضاً على المحركات الثلاثة مع `study: simulation`. اقرأ
  [بروتين في الماء](KIDEPOLKU_LANGUAGE_AR.md#بروتين-في-الماء).
- الأمر `--check` يعرض كل القيم الافتراضية قبل أي حساب.
- كل تشغيل يُحفظ في مجلد جديد مرقم، ولا يُستبدل أي ملف.
- مع `engine: all`، إذا فشل محرك واحد تُحفظ نتائج المحركات الأخرى.
- القيمة التي تظهر دون ± لم تستقر بعد أو عيناتها قليلة. زد زمن المحاكاة.

## التشغيل على Slurm

```bash
kidepolku job argon.study --account project_2001234 --setup "export PATH=$HOME/kidepolku/bin:\$PATH"
sbatch argon.sbatch
```

## اتفاق المحركات

قورن كل محرك ببرنامج مونت كارلو مستقل للنموذج نفسه، بستة عشر تشغيلا مستقلا في
أربع حالات. اتفقت المقارنات الست والثلاثون كلها. التفاصيل في
[تقرير التحقق](MVP_VALIDATION.md).

ذكرت نسخة سابقة من هذه الصفحة أن حرارة GROMACS أعلى من المطلوب بمقدار 0.13 كلفن.
كان ذلك خطأ سببه قلة عدد التشغيلات. بعد 256 تشغيلا جديدا كانت النتيجة
84.993 ± 0.015 كلفن، والمطلوب 85.

## الحدود

- مادة واحدة في كل دراسة. لا مخاليط ولا شحنات.
- الخطأ المعروض من تشغيل واحد، وقد يكون أصغر من الحقيقي حتى مرتين في
  التشغيلات القصيرة. استعمل عدة بذور عشوائية قبل النشر.
- عقدة واحدة فقط، دون MPI ودون GPU. لم يُختبر ملف Slurm على Roihu.
- دراسة `protein` لا تتجاوز 2 بيكوثانية لكل مرحلة، و`solution` مدتها الافتراضية 5.
  هذه بداية قصيرة ولا تثبت التوازن ولا الاستقرار.
