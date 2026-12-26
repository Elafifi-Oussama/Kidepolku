<div dir="rtl">

# كل أدوات المحركات · [English](TOOLS.md)

لـKidepolku كلمات خاصة به للدراسات الشائعة، وهو يتحقق منها. المحركات تستطيع
أكثر من ذلك بكثير. هذه الصفحة عن الوصول إلى كل أدواتها من مكان واحد.

## ابحث عن أداة

<div dir="ltr">

```bash
kidepolku tools                       # عدد الأدوات في كل محرك
kidepolku tools لزوجة                 # بحث بالعربية
kidepolku tools viscosity             # بحث بالإنجليزية
kidepolku tools --engine LAMMPS --all
```

</div>

يُسأل كل محرك مثبّت عن أدواته. أما المحرك غير الموجود على حاسوبك فتظهر قائمته
من نسخة أُخذت بالطريقة نفسها على حاسوب آخر. في الاستوديو افتح **الأدوات**.
العلامة بجانب كل أداة تبيّن طريقة استعمالها:

| العلامة | المعنى |
| --- | --- |
| متحقق منها | يكتبها Kidepolku لإحدى كلمات الدراسة ويقارنها بنتيجة مستقلة |
| يكتبها البرنامج | يكتبها Kidepolku، لكنها لم تُقارن بنتيجة مستقلة. قد تكون القوة قورنت بمشتقة طاقة المحرك نفسه |
| تعمل هنا | أمر من GROMACS أو برنامج من Quantum ESPRESSO أو خيار من xTB يشغّله Kidepolku |
| سطر أصلي | تُكتب في الدراسة تحت `native` مع LAMMPS وGROMACS وOpenMM |
| بايثون | صنف أو وحدة لبرنامجك الخاص |
| ملف إدخال | كلمة في ملف إدخال المحرك نفسه |

## حلّل أي تشغيل بأدوات GROMACS

يمكن أن تنتهي الدراسة بأدوات من GROMACS. تعمل هذه الأدوات على نتيجة **كل** محرك،
لأن Kidepolku يحوّل المرحلة الأخيرة من LAMMPS أو OpenMM إلى مسار GROMACS بالجزيئات
نفسها.

<div dir="ltr">

```text
tool msd: -sel water_O -trestart 0.5
tool hbond: -r water -t water
tool rms:
  groups: ethanol ethanol
```

</div>

الخيارات هي خيارات GROMACS نفسها. المجموعات هي `System`، وكل جزيء مثل `water`،
وكل ذرة فيه مثل `water_O`. الأدوات التي تسأل عن مجموعات تأخذها بالترتيب بعد
`groups`. ويمكن فعل الشيء نفسه لاحقاً على تشغيل منته:

<div dir="ltr">

```bash
kidepolku tool msd --on simulation-runs/001/LAMMPS -- -sel water_O
kidepolku tool rms --on simulation-runs/001/LAMMPS --groups ethanol ethanol
```

</div>

يأخذ كل استعمال مجلداً مرقّماً داخل `tools` فيه الأمر وبصمات الملفات والرسائل
والنتائج. وتستطيع الأداة قراءة ما كتبته أداة قبلها، مثل `anaeig` بعد `covar`.
أما `energy` و`bar` فتقرآن ملف طاقة GROMACS، فتحتاجان إلى تشغيل على GROMACS.

## اكتب أسطراً أصلية في الدراسة

<div dir="ltr">

```text
native LAMMPS:
  compute vacf all vacf
  fix out all ave/time 10 1 10 c_vacf[4] file vacf.dat

native OpenMM:
  wall = mm.CustomExternalForce("k*z^2")
  wall.addGlobalParameter("k", 10.0)
  for i in atoms["water.O"]:
      wall.addParticle(i, [])
  system.addForce(wall)
```

</div>

- تصل الأسطر إلى المحرك كما هي. **لا يتحقق Kidepolku منها**، ويذكر ذلك في
  النتائج. أما الطاقة الابتدائية فيُتحقق منها من دون هذه الأسطر.
- الأسطر المكتوبة للدراسة كلها تُعطى لكل مرحلة وتُزال بعدها. الملف الذي تكتبه
  يحتوي على المرحلة الأخيرة.
- تفاعلات LAMMPS مثل `pair_style mie/cut` تُكتب للدراسة كلها، وتُنسخ ملفات
  المعاملات الموجودة بجانب الدراسة إلى مجلد التشغيل.
- إذا كتبت خياراً تحدده كلمة في الدراسة، يُرفض ويُذكر اسم الكلمة.
- مع `engine: all` تُترك المحركات التي ليس لها أسطر أصلية، لأنها ستحسب شيئاً آخر.
- تُرفض الأسطر التي تشغّل برامج أخرى، أو تنفّذ بايثون داخل LAMMPS، أو تخرج من
  مجلد التشغيل. وأسطر OpenMM تستطيع إنشاء القوى فقط. فلا تستطيع دراسة وصلتك من
  شخص آخر أن تشغّل برنامجاً على حاسوبك بهذه الطريقة.

## شغّل أي برنامج من المحركات

<div dir="ltr">

```bash
kidepolku tool xtb -- molecule.xyz --ohess
kidepolku tool pw.x -- -i silicon.in
kidepolku tool cp2k -- -i water.inp
```

</div>

يعمل البرنامج في المجلد الحالي كما في الطرفية تماماً، ويضيف Kidepolku سجلاً
بالأمر وبصمات المدخلات والملفات الجديدة في `kidepolku-tools`.

## ثبّت محركات أكثر على Linux

يثبّت `install/linux.sh` محركات LAMMPS وGROMACS وOpenMM وxTB وtblite وMOPAC
وPySCF. ويضيف أمر واحد بقية المحركات، كل واحد في مجلد مستقل:

<div dir="ltr">

```bash
bash install/more.sh $HOME/kidepolku all
bash install/more.sh $HOME/kidepolku ambertools psi4      # أو بعضها فقط
```

</div>

تحتاج الستة كلها إلى تنزيل نحو 2.3 GB ومساحة 7.5 GB.

## الحدود

- القائمة قائمة أسماء. إذا كانت نسخة LAMMPS لديك دون حزمة معينة فلن تظهر أدواتها.
- لا تحتوي نسخة Windows على GROMACS، فالأدوات التي تعمل على الدراسات المنتهية
  تحتاج إلى Linux. ويبقى شرحها ظاهراً في القائمة.
- تقرأ أدوات GROMACS المرحلة الأخيرة فقط، بدقة مفردة.
- يعرض الشكل ثلاثي الأبعاد حتى 6000 ذرة و60 بنية.

</div>
