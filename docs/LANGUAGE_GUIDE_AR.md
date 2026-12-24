# دليل لغة Kidepolku · [English](LANGUAGE_GUIDE.md)

[موقع المشروع](https://elafifi-oussama.github.io/Kidepolku/) · [فيديوهات Kidepolku على YouTube](https://www.youtube.com/@Kidepolku/videos)

## افتح واجهة الباحث

من مجلد المشروع وباستخدام Python 3.11 أو أحدث، شغّل الأمرين التاليين
وافتح الرابط الخاص كاملًا في متصفح الجهاز نفسه. أبقِ الطرفية مفتوحة.

```bash
python -m pip install ".[rdkit]"
kidepolku studio
```

1. جرّب أحد الأمثلة الستة أو ابحث عن مركّب عام بالاسم أو الصيغة أو بنية
   SMILES مثل `CCO`. قد يرسل البحث مدخلاتك إلى PubChem. استخدم
   `kidepolku studio --offline` للاكتفاء بالأمثلة والبيانات المحفوظة.
2. راجع معرّف CID والاسم العلمي. اسحب لتدوير الجزيء. حدّد ذرّتين لقياس
   المسافة بالنانومتر، أو ثلاثًا لقياس الزاوية بالدرجات عند الذرّة الثانية.
   يمكنك تعديل ذرّة في نسخة منفصلة، ويشمل الحساب الجزيء كاملًا.
3. اختر نوع الدراسة والمحرّك والإعدادات. اضغط **Review calculation**
   لمراجعة الطلب ثم **Run calculation** للتشغيل الفعلي. يحتاج كل محرّك
   إلى تثبيت منفصل. تدعم الواجهة جزيئات صغيرة متعادلة ضمن شروط محدّدة.
4. افتح **Results** لرؤية الرسم وتنزيل CSV وملف JSON. تجد الملفات أيضًا
   في مجلد `kidepolku-runs`. لا تكفي المحاكاة القصيرة لإثبات الاتزان أو
   الذوبانية. راجع [القيود العلمية وخطوات التشغيل](STUDIO.md).

## افحص الحركة والثبات

1. افتح **Analyze** واختر **Argon · recorded example**. حدّد **RMSD** من
   **Observable** وحرّك المؤشر إلى 4 بيكوثوانٍ. يصل الانحراف عن الإطار
   الأول بعد المحاذاة إلى 0.261081 نانومتر. رصد البرنامج تغيّرًا محتملًا بين
   نصفي المسار. تعني **Withheld** أن البيانات لا تكفي لتقدير الخطأ المعياري بثقة.
2. اختر **RMSF** لفحص تذبذب كل ذرة حول موضعها المتوسط، أو **Pair distance
   and contacts** لعدّ الإطارات التي تقل فيها المسافة بين الذرتين 1 و2 عن
   0.4 نانومتر. يعرض **Pressure** الضغط بوحدة MPa. يشمل التحليل بداية التشغيل.
3. لحفظ مسار جديد استعمل `LAMMPS(image_flags=True, dump_every=10)` في
   بايثون. في النسخة المثبتة اختر **LAMMPS · custom dump** وملف المسار.
   أدخل خطوة التكامل بالفيمتوثانية وأكّد الوحدات وثبات المعرّفات. اختر طريقة
   المحاذاة عند حساب RMSD، ثم اضغط **Analyze files**. نزّل **Export CSV**
   للقيم و**Analysis JSON** للإعدادات والبصمات والتحذيرات.
4. تأكّد من أن الذرات التي اخترتها تشكّل بنية متصلة عند البداية إذا كانت جزءًا
   من جزيء. يحتاج DCD إلى خريطة الذرات الموثوقة من منتج الملف. راجع
   [شروط الملفات](STUDIO_ANALYSIS.md). لا يثبت هذا الفحص الاتزان الفيزيائي.

### شاهد حركة البروتين وافحصها

افتح **Analyze** ثم اختر **Ubiquitin · OpenMM example** من **Data source**.
من قائمة **Observable** يمكنك فحص المسار نفسه بأربع طرق.

1. **3D trajectory viewer** — اضغط **Play** ودوّر السلسلة. اختر ذرتين من
   ذرات الكربون ألفا لقياس المسافة بينهما، أو ثلاثًا لقياس الزاوية عند الثانية.
   الخطوط توضح ترتيب الأحماض الأمينية فقط.
2. **Cα contact map** — اختر حمضين أمينيين لمعرفة عدد الإطارات التي كانت
   المسافة فيها بين ذرتي الكربون ألفا أقل من 0.8 نانومتر. حدث ذلك مرة على
   الأقل في 351 زوجًا، ويشمل العدد الجيران المتتاليين في السلسلة.
3. **Radius of gyration** — بلغ متوسط نصف قطر الدوران المحسوب بكتل ذرات
   البروتين الـ1,231 نحو 1.190596 نانومتر. عدد الإطارات غير كافٍ لتقدير
   الخطأ المعياري المصحّح.
4. **Hydrogen bond · assigned triple** — استوفت ذرّتا N وH في Lys27 وذرّة O
   في Ile23 شرطي المسافة والزاوية في 28 إطارًا من 31. حرّك المؤشر إلى النقاط
   البرتقالية لفحص الإطارات الثلاثة الأخرى.

يشمل المثال بداية التشغيل بعد أن بلغ تقليل الطاقة حدّ التكرارات. مدّته 1.2
بيكوثانية فقط، فلا يثبت استقرار البروتين أو عمر الرابطة. لملفاتك اختر
**PDB + DCD + atom map**. تحتاج إلى خريطة موثوقة من كاتب المسار، وكتل
الذرات لحساب نصف القطر وروابطها لفحص الرابطة الهيدروجينية. راجع
[طريقة توليد الملفات وحدود التحليل](STUDIO_ANALYSIS.md#inspect-a-protein).

### شاهد شكل الجزيء وطيات البروتين

في مساحة الجزيئات اضغط **Explore 3D**. اختر **Space fill** لرؤية الحجم الذي
تشغله الذرات، أو **Ball & stick** لرؤية طريقة اتصالها. يغيّر العرض ما تراه
فقط، وتبقى إحداثيات الحساب محفوظة.

للبروتين افتح **Analyze** ثم **Ubiquitin · OpenMM example**. اختر
**3D protein explorer** ثم **Expand**. الشريط الأحمر يبيّن الحلزونات،
والذهبي البنية الممتدة ومنها صفائح بيتا، والفيروزي الأشكال الأخرى. اسحب
لتدوير البروتين واضغط **Play** لعرض الإطارات المحفوظة.

من قائمة **Observable** تستطيع اختيار أربع أدوات إضافية.

- **SASA** تحسب المساحة المتاحة للمذيب بالنانومتر المربّع لكل إطار ولكل حمض أميني.
- **DSSP** يبيّن تغيّر تصنيف البنية الثانوية عبر الإطارات. قد تختلف تصنيفات البرامج.
- **Ramachandran** يعرض زاويتي φ وψ للأحماض الأمينية الداخلية. انقر على نقطة
  لقراءة الزاويتين. لا يصدر المخطط حكمًا آليًا على جودة التركيب.
- **Hydrogen bonds · backbone scan** يبحث تلقائيًا بين N–H وO في العمود
  الفقري عندما يكون الفرق بين موضعي الحمضين اثنين على الأقل. يتطلّب ذرات
  هيدروجين صريحة. لا يشمل السلاسل الجانبية أو جزيئات الماء.

لاستخدام ملفاتك ثبّت `python -m pip install ".[rdkit,mdanalysis,mdtraj]"`
من مجلد المشروع. تحتاج إلى سلسلة بروتينية واحدة متصلة وخريطة الروابط الموثوقة.
راجع [الشروط والنتائج](STUDIO_ANALYSIS.md#protein-tools).

### شاهد المركّب داخل البروتين

في **Analyze** اختر **BRD4 + JQ1 · 3MXF example**. اضغط **Surface** لترى
موضع المركّب على سطح البروتين، ثم **Pocket** لفحص الأحماض الأمينية القريبة.
اختر مسافة من **Contact map** لتحديد الذرتين. لتجربة المثال نفسه دون اتصال استخدم

```python
from kidepolku import ProteinComplex, nm

complex_model = ProteinComplex.example()
pocket = complex_model.binding_pocket(within=0.40 * nm)
print(len(pocket.residues), len(pocket.contacts))
nearest = pocket.contacts[0]
print(nearest.protein.name, nearest.ligand.name, nearest.distance)
```

عند حدّ 0.40 نانومتر يظهر 47 زوجًا من الذرات الثقيلة موزّعة على 10 أحماض أمينية.
أقرب زوج هو ND2 في Asn140 وNAP في JQ1 بمسافة 0.31485 نانومتر.
في النسخة المثبتة اختر **Protein + ligand · PDB** وحدّد المركّب وأي موضع
بديل صراحة. تعتمد [الخريطة](STUDIO_ANALYSIS.md#protein-and-ligand-in-one-pdb)
على موضع المركّب الموجود في الملف. المسافة وحدها لا تثبت نوع الرابطة أو قوة الارتباط.

### افحص هندسة الروابط الهيدروجينية المحتملة

في ملف 3MXF الأصلي 47 تماسًا ضمن 0.40 نانومتر، لكن لا توجد إحداثيات
للهيدروجين. اختر نموذج البروتين المحفوظ صراحةً لتفحص الزوايا.

```text
>>> from kidepolku import ProteinComplex, nm
>>> model = ProteinComplex.example()
>>> raw = model.interactions(within=0.40 * nm)
>>> print(len(raw.contacts), raw.provenance["hydrogens"]["hydrogen_count"])
47 0
>>> screen = model.interactions(within=0.40 * nm, hydrogens="recorded")
>>> hit, = screen.hydrogen_bond_candidates
>>> print(hit.hydrogen.name, round(hit.hydrogen_acceptor.value, 5), round(hit.angle_degrees, 2))
HD21 0.21794 162.58
```

في الاستوديو اختر **Hydrogen source → Modelled H · pH 7** ثم
**H-bond candidates** واضغط **Focus pair**. في الزوج Asn140 وJQ1 تبلغ
المسافة من HD21 إلى NAP نحو 0.21794 نانومتر والزاوية عند HD21 تساوي
162.58°. اختر HD22 فتتغير الزاوية إلى 46.06° فقط. حُسبت مواضع الهيدروجين
للبروتين المعزول دون المركّب. [هذا الفحص الهندسي](INTERACTIONS.md) لا يثبت
وجود الرابطة أو قوة الارتباط. عند فتح ملفك يتطلب الفحص الافتراضي اتصالًا
واحدًا صريحًا لكل هيدروجين مستخدم عبر سجلات `CONECT`.

### قارن وضعيات المركّب داخل البروتين

ثبّت الإضافة بالأمر `python -m pip install ".[docking]"`. في هذا المثال
نحدّد الجيب من بنية 3MXF ونبدأ البحث ببنية ثلاثية الأبعاد جديدة لمركّب JQ1.

```text
>>> from kidepolku import Docking
>>> plan = Docking.example()
>>> print(plan.review)
```

راجع صيغة JQ1 ذات الشحنة ‎+1‎، وتحضير البروتين، وصندوق البحث بطول ضلع
2.2 نانومتر. إذا وافقت على الإعدادات، أكمل في الجلسة نفسها.

```text
>>> result = plan.run(seed=42, reviewed=True)
>>> for pose in result.poses:
...     print(pose.rank, pose.score_kcal_per_mol, pose.rmsd)
```

بلغت درجة الوضعية الأولى في تجربتنا ‎−7.947‎ كيلو كالوري لكل مول.
بلغ الانحراف عن الموضع البلوري ‎0.0568‎ نانومتر دون محاذاة الليغاند بعد البحث.
لا تثبت الدرجة قوة الارتباط. في **Analyze → Dock ligand · Vina** اختر
**Crystal overlay** لمقارنة الوضعيات. لتجربة مركّب آخر اختر **Dock in BRD4**
بعد تحضيره. تقتصر المقارنة بالوضعية البلورية على [مثال JQ1](DOCKING.md).

### تتبّع حركة الوضعية المختارة في الماء

استخدم [بيئة OpenFF والالتحام](COMPLEX_MD.md) مع نتيجة البحث السابقة.
اختر رقم الوضعية التي تريد دراستها. يبدأ الترقيم من 1.

```text
>>> startup = result.dynamics(pose=1)
>>> print(startup.review)
```

راجع شحنة الجزيء والبروتين ودرجة الحرارة المستهدفة قبل الموافقة.

```text
>>> md = startup.run(seed=42, steps=200, every=10, reviewed=True)
>>> end = md.samples[-1]
>>> print(end.time, end.ligand_rmsd, end.protein_rmsd, end.contacts)
```

في تجربة BRD4 مع JQ1 عند 0.2 بيكوثانية، بلغ انحراف الجزيء 0.04268
نانومتر وانحراف ذرات الكربون ألفا في البروتين 0.02673 نانومتر.
استخدمنا ذرات الكربون ألفا وحدها لمحاذاة المعقّد على الإطار الأول
بعد خفض الطاقة. وجدنا 42 زوجًا من الذرات الثقيلة بين الجزيء والبروتين
ضمن 0.40 نانومتر. انتهت الحرارة عند 191.8 كلفن والهدف 300 كلفن.
هذه بداية قصيرة لا تثبت الاتزان أو استقرار الارتباط.

في Studio اختر **Simulate pose 1** ثم راجع الإعدادات واضغط **Run OpenMM**.
شغّل الحركة بزر **Play** وتتبّع الإطارات بشريط الزمن.

### ما الأحماض الأمينية التي تتلامس مع الجزيء؟

في **Protein–ligand** افتح **Interaction map** واختر **Hydrogen geometry**.
في مثال BRD4 مع JQ1، اختر البقية `A:ASN99` حسب ترقيم ملف النظام.
من القائمة فوق العرض ثلاثي الأبعاد اختر المجموعة الأولى ثم الثانية.
تحقّق الشرط الهندسي في 19 إطارًا للأولى و14 للثانية من أصل 21.
تحقّق واحد منهما على الأقل في كل إطار، لذلك تظهر للبقية نسبة 100%.
جرّب الإطار رقم 8 الذي يبدأ ترقيمه من الصفر لتلاحظ الفرق.

استخدم `show_contacts(md)` مع نتيجة التشغيل السابقة.

```python
def show_contacts(md):
    report = md.interactions()
    for phase in report["stages"]:
        for hit in phase["residues"]["hydrophobic"]:
            print(phase["ensemble"], hit["residue"], hit["occupancy"])
```

يمكنك استبدال `hydrophobic` بـ `contact` للتلامس أو `hydrogen` للهندسة
الهيدروجينية أو `salt_bridge` للجسور الملحية أو `parallel` و`edge_face`
للحلقات العطرية. استخدم `phase["pairs"]` لتفاصيل الذرات. احتفظ بملف
`placed.sdf` الأصلي داخل مجلد التشغيل. تُحسب النسب لكل مرحلة على حدة.
هذه [شروط هندسية](COMPLEX_MD.md#interaction-map) ولا تثبت قوة الارتباط
أو عمر الرابطة.

### متى يشكّل الماء جسرًا بين البروتين والجزيء؟

اكتب `show_waters(md)` مع نتيجة التشغيل السابقة، أو اختر
**Protein–ligand → Water bridges** في Studio. في تسجيل البداية اقترب
الأكسجين رقم 18593 من الطرفين في 5 إطارات من أصل 21. لم يستوفِ
أيّ من جزيئَي الماء القريبين شرطي الجسر معًا.

```python
def show_waters(md):
    for phase in md.water_bridges()["stages"]:
        print(phase["ensemble"], phase["pocket_counts"])
        for link in phase["connections"]:
            print(link["sites"], link["occupancy"], link["oxygen_serials_by_frame"])
```

يتتبّع `bridges` جزيء الماء نفسه عبر رقم الأكسجين، ويحسب `connections`
الإطارات التي وصل فيها أيّ ماء بين الذرّتين نفسيهما. النسبة تخصّ
الإطارات المحفوظة فقط، ولا تقيس زمن بقاء الماء. راجع
[الشروط الهندسية وحدود القياس](COMPLEX_MD.md#water-bridges).

### هل يتكرّر التفاعل في تشغيلات مستقلة؟

اختر **Protein–ligand → Compare replicas** ثم المرحلة ونوع التفاعل.
يمثّل كل سطر تشغيلًا مستقلًا. استعمل الوضعية نفسها مع بذور بداية
مختلفة، مثل 42 و142 و242.

```python
from kidepolku import compare_interactions


def compare_contacts(starts, conditioned):
    report = compare_interactions(*conditioned, startups=starts)
    for phase in report["stages"]:
        for kind in ("contact", "hydrogen", "water_bridge"):
            for row in phase["classes"][kind]["residues"]:
                print(phase["ensemble"], row["residue"], row["occupancies"], row["sem"])
    return report
```

مرّر تشغيلات البداية بترتيب تشغيلات التهيئة المرتبطة بها. لمقارنة
البدايات وحدها استعمل `compare_interactions(*starts)`. إذا غاب التفاعل
في تشغيل، تدخل نسبته بصفر. لكل تشغيل الوزن نفسه، ونقدّر عدم اليقين
من اختلاف النسب بين التشغيلات. إذا تساوت النسب، فلا يمكن تحديد مجال
ثقة مفيد. راجع [حدود المقارنة](COMPLEX_MD.md#interaction-replicas)
قبل تفسير هذه العينات القصيرة.

### تابع حركة الجزيء داخل جيب البروتين

افتح **Protein–ligand → Ligand stability**. اختر تشغيلًا وحرّك شريط الزمن.
قارن وضعية البداية باللون الفيروزي مع الجزيء في اللحظة التي اخترتها.
يعرض **Centroid shift** مقدار انتقال مركز الذرات الثقيلة، ويقيس
**Shape RMSD** تغيّر الشكل بعد إزالة أثر الانتقال والدوران.
المسافات بالنانومتر والزوايا بالدرجات.

```python
from kidepolku import compare_ligand_stability


def inspect_ligand(starts, conditioned):
    motion = conditioned[0].ligand_stability()
    print(motion["units"], motion["stages"][-1]["frames"][-1]["values"])
    result = compare_ligand_stability(*conditioned, startups=starts)
    for stage in result["comparisons"]:
        pose = stage["metrics"]["pose_rmsd"]
        print(stage["ensemble"], pose["mean"], pose["sem"], pose["unit"])
    return result
```

مرّر تشغيلات البداية وتشغيلات التهيئة بالترتيب نفسه. لتشغيل واحد يكفي
`md.ligand_stability()`. نطابق البروتين مع الخطوة صفر من كل تشغيل
ونحتفظ بالمرجع نفسه عند الانتقال إلى NPT. في
[مثال التشغيلات الثلاثة](COMPLEX_MD.md#ligand-stability) بلغ متوسط
**Pose RMSD** في NPT مقدار ‎0.0635 ± 0.0050 نانومتر. يمثّل الرقم بعد
علامة ± الخطأ المعياري بين التشغيلات. تصف هذه النتيجة الحركة المبكرة
ولا تثبت استقرار الارتباط.

### تابع حركة جيب الارتباط

افتح **Protein–ligand → Pocket dynamics** واختر القياس والحمض الأميني
ومرحلة المحاكاة. تظهر المواقع المختارة بالأزرق. حرّك شريط الزمن وقارن
بخطوة البداية. يعرض الجدول ملخّص كل تشغيل والخطأ المعياري بين التشغيلات.

```python
from kidepolku import compare_pocket_dynamics


def inspect_pocket(starts, conditioned):
    pocket = conditioned[0].pocket_dynamics()
    print(pocket["view"]["residues"])
    comparison = compare_pocket_dynamics(*conditioned, startups=starts)
    for row in comparison["comparisons"][-1]["metrics"]["ca_rmsf"]:
        print(row["sites"], row["mean"], row["sem"], "nm")
    return comparison
```

مرّر البدايات وتشغيلات التهيئة المرتبطة بها بالترتيب نفسه. يختار البرنامج
أقرب ستة مواقع عند الخطوة صفر من التشغيل ذي أصغر بذرة، ويقارنها في
جميع التشغيلات. لتشغيل واحد يكفي `md.pocket_dynamics()`.
تصف [القياسات العشرة](POCKET_DYNAMICS.md) الحركة المحلية، ولا يكفي
عدد الإطارات المتتالية لإثبات مدة التلامس الفعلية.

### افحص الاتزان قبل تفسير الحركة

اضغط **Mode · General** قرب الشعار واختر التخصص. يركّز **Proteins** على
البنية والتحضير، و**Peptides** على زوايا السلسلة وتحليل مسار الببتيد.
يستخدم مثال التدريب بروتين يوبيكويتين. يفتح **Quantum chemistry** حسابات
الجزيئات. زر **All tools** يعيد كل الأدوات. احفظ تحليلك قبل تبديل الوضع.

في **Molecular dynamics** أو **Protein–ligand** اختر **Equilibration &
stability** لقراءة المثال المسجل. قارن نصفي كل مرحلة، وتابع الحرارة والضغط
وطاقة الوضع والانحراف. يعرض **RMSF** التذبذب حول الموضع المتوسط، وتبيّن
نسب التلامس عدد الإطارات التي ظهر فيها كل زوج. الضغط غير مسجل في البداية
القديمة. يمكنك تنزيل بيانات المرحلة بصيغة CSV والتقرير الكامل بصيغة JSON.

لتكملة تجربة محلية ثبّت [بيئة المحاكاة مع MDTraj](COMPLEX_MD.md).
راجع أولًا 500 خطوة بحجم ثابت ثم 2500 خطوة مع ضبط الضغط، بهدف 300 كلفن
و1 بار. بعد الموافقة استخدم **Review equilibration** ثم **Run NVT + NPT**
أو تابع من المتغير السابق في بايثون.

```text
>>> from kidepolku import bar
>>> run = md.equilibrate(seed=84, pressure=1*bar, reviewed=True)
>>> for phase in run.stability()["stages"]:
...     temp = phase["metrics"]["temperature"]
...     print(phase["ensemble"], temp["mean"], temp["unit"], temp["warnings"])
```

في التجربة المسجلة بلغ متوسط الحرارة في نصفي مرحلة NPT نحو 266.86 ثم
287.24 كلفن. الحرارة ما زالت تتغير، لذلك حجب البرنامج تقدير عدم اليقين
واحتفظ بكل العينات. هذه المدة القصيرة لا تثبت الاتزان أو استقرار الارتباط.

### استأنف المحاكاة عند ضغط وحرارة مضبوطين

بعد مراجعة مرحلة التهيئة السابقة افتح **Equilibration & stability**.
اختر **Review NPT extension** لبدء أول مقطع من الحالة المحفوظة ببذرة جديدة.
في المقطع التالي اختر **Review checkpoint restart** على الجهاز نفسه.
يحافظ البرنامج على فاصل القياس ويتابع من ملف الحفظ دون طلب بذرة أخرى.

```text
>>> from kidepolku import ComplexRun
>>> a = run.extend_npt(steps=1000, every=10, seed=114, reviewed=True, directory="npt1")
>>> b = ComplexRun.open("npt1").extend_npt(steps=1000, every=10, reviewed=True, directory="npt2")
>>> window = a.npt_window(b, discard=0)
>>> print(window["metrics"]["pressure"]["warnings"])
```

اختر **Box volume** لمتابعة حجم الصندوق. [المقطعان المسجلان](COMPLEX_MD.md#resume-npt-in-separate-blocks)
جزءان من مسار واحد. لم تكفِ العينات المستقلة لتقدير عدم اليقين في الضغط.

لقراءة ملفاتك افتح **Molecular dynamics** واختر **OpenMM state CSV** أو
**GROMACS energy** أو **LAMMPS log**. أدخل عدد الذرات والخطوة الزمنية لملف
GROMACS المدعوم. اترك **Leading samples to discard** على صفر للاحتفاظ بكل
العينات. قارن [الفترة الزمنية نفسها](STUDIO_ANALYSIS.md#compare-engine-reports)
في كل ملف. مسجّل الحالة في OpenMM لا يعطي قياسًا للضغط.

### راجع تحضير البروتين

في **Analyze** اختر **Prepare protein · PDB**. يعرض البرنامج الذرات الناقصة
والمكوّنات التي ستُستبعد. تحتاج إلى إضافة openmm عند تشغيل المثال ببايثون.

```text
>>> from kidepolku import ProteinPreparation
>>> plan = ProteinPreparation.example(altloc="A")
>>> print(plan.missing_atoms)
('A:141:LYS:CD', 'A:141:LYS:CE', 'A:141:LYS:NZ')
>>> print(plan.review)
```

بعد المراجعة وافق على إعادة بناء الذرات الناقصة إذا كان ذلك مناسبًا لدراستك.
قارن **Deposited** و**Prepared**. الهالات الذهبية حول الذرات الثقيلة المضافة.
عند pH يساوي 7 أضاف البرنامج ثلاث ذرات ثقيلة و1,059 ذرة هيدروجين.
أصبحت شحنة البروتين المعزول ‎+1 e. يستبعد هذا المسار المركّب JQ1 والماء والأيونات.
راجع [الشروط](PROTEIN_PREPARATION.md) قبل الاستخدام. لا يحسب البرنامج pKa أو قوة الارتباط.

### حاكِ بروتينًا معزولًا في الماء

تابع من نموذج BRD4 الذي راجعته أعلاه. في وضع **Proteins** اختر
**Simulate in water** بعد تحضير السلسلة. في بايثون اكتب

```text
>>> from kidepolku import OpenMM, kJ_per_mol, nm
>>> protein = plan.prepare(pH=7, seed=42, reviewed=True, rebuild_missing=True)
>>> box = protein.in_water(seed=84, nvt_steps=25, npt_steps=50, ca_restraint=500*kJ_per_mol/nm**2)
>>> print(box.review)
```

راجع الشحنة وعدد جزيئات الماء والأيونات قبل الموافقة. يقيّد البرنامج ذرات
Cα أثناء تقليل الطاقة والتسخين بحجم ثابت، ثم يرفع القيد عند بدء مرحلة NPT.

```text
>>> run = box.run(backend=OpenMM(), reviewed=True)
>>> print(run.temperature, run.pressure, run.density)
>>> print(run.measurements["metrics"]["ca_rmsd"]["values"][-1])
```

يحتوي صندوق المثال على 7,340 جزيء ماء و20 أيون صوديوم و21 أيون كلوريد.
العيّنات العشر لا تكفي لتقدير موثوق لعدم اليقين. قارن الحرارة والضغط بالقيم
المطلوبة. صِغر الانحراف RMSD وحده لا يثبت استقرار البروتين.
راجع [إعدادات OpenMM وحدود التجربة](OPENMM_TOOLS.md).

### استئناف محاكاة بروتين من آخر مرحلة مكتملة

احتفظ بمجلد التشغيل كاملًا واستخدم الجهاز نفسه وإصدار OpenMM نفسه.
إذا أعدت فتح بايثون، ضع مسار المجلد مكان `run.directory`.

```text
>>> from kidepolku import ProteinRun
>>> prior = ProteinRun.open(run.directory)
>>> print(prior.review_extension(steps=500))
```

تحقق من مصدر الملف ومدة التشغيل الإضافية قبل الموافقة.

```text
>>> block = prior.extend_npt(steps=500, reviewed=True)
>>> report = prior.npt_window(block)
>>> print(report["frames"], report["metrics"]["temperature"]["mean"])
```

في المثال السابق نحصل على 110 عيّنات من مسار واحد مترابط زمنيًا، بواقع
عيّنة كل خمس خطوات. لا تُحذف أي عيّنة تلقائيًا. يمكنك تحديد عدد العيّنات
الأولى التي تريد استبعادها باستخدام `discard` في `npt_window`.
في **Proteins → Protein in water** اختر **Saved in this session** ثم
**Review continuation**. راجع [الحدود والفحوص](OPENMM_TOOLS.md#continue-a-saved-run).

### أي الأحماض الأمينية تحرّكت أكثر؟

بعد تثبيت إضافتي OpenMM وMDTraj، يمكنك تحليل المقطعين السابقين كمسار واحد.
لتحليل المقطع الأول وحده استخدم `prior.protein_stability()`.

```text
>>> structure = prior.protein_stability(block)
>>> values = structure["ca_rmsf_nm"]
>>> print(structure["labels"][values.index(max(values))], max(values), "nm")
>>> print(structure["gyration"]["mean"], "nm")
>>> print(structure["backbone"]["counts"][-1], structure["dssp"][-1])
```

في **Proteins → Protein in water → Protein stability** اختر القياس.
نحاذي ذرات Cα إلى أول إطار احتفظنا به، ثم نقيس تذبذب كل ذرة حول متوسط
موضعها. يعتمد نصف قطر الدوران على كتل جميع ذرات البروتين. يصف عدد
الروابط الهيدروجينية هندسة العمود الفقري في كل إطار. تتبع حروف DSSP
ترتيب الأحماض الأمينية. لا يثبت المسار القصير استقرار البروتين.
راجع [طرق الحساب وحدودها](OPENMM_TOOLS.md#protein-stability).

### اختر حالة الليغاند

في **Analyze** اختر **Prepare ligand · 3D** ثم راجع رسم الأسبرين وشحنته.
يمكنك تشغيل المثال المحفوظ دون اتصال بعد تثبيت إضافة RDKit. اقرأ ناتج
`ligand.forms` قبل اختيار الحالة وتأكيد المراجعة.

```text
>>> from kidepolku import LigandPreparation
>>> from kidepolku.studio import example
>>> ligand = LigandPreparation.from_pubchem(example(2244), confirm_cid=2244)
>>> print(ligand.forms)
>>> model = ligand.prepare(form="carboxylate", reviewed=True)
>>> print(model.formula, model.charge)
C9H7O4- -1 e
>>> model.save("aspirin-anion")
```

يحتوي الأسبرين المتعادل على 21 ذرة. بعد فقد بروتون تصبح الشحنة ‎−1 e
وعدد الذرات 20. لإدخال بنية محلية جرّب `LigandPreparation.from_smiles("CCN")`.
يعرض البرنامج خيارات محدودة، ولا يتنبأ بالحالة السائدة عند قيمة pH معيّنة
أو بموضع الارتباط بالبروتين. راجع [الحدود وفحوص الملفات](LIGAND_PREPARATION.md).

### افحص البنية والانتشار

1. في **Analyze** اختر **RDF** لرؤية توزّع المسافات بين ذرات العنصر نفسه.
   أعلى قيمة في مثال الأرجون ذي 216 ذرة تقع في النطاق من 0.36 إلى أقل من
   0.38 نانومتر. يبيّن المؤشر عدد الأزواج ومتوسط عدد الجيران حتى الحد الأعلى.
2. اختر **MSD** لرؤية متوسط مربع الإزاحة. عند فاصل زمني قدره بيكوثانية
   واحدة بلغ المتوسط 0.016018 نانومتر مربع. يشمل الحساب كل أزواج الإطارات
   التي يفصل بينها هذا الزمن، ويحتاج إلى عدّادات العبور. تتداخل نقاط البداية
   ولذلك لا يعاملها البرنامج كعينات مستقلة.
3. اختر **Self-diffusion** ثم **Estimates by seed**. هذا مثال منفصل لخمس
   محاكيات، في كل منها 125 ذرة. بلغ المتوسط 0.002035 نانومتر مربع لكل
   بيكوثانية، وفاصل الثقة 95% من 0.001917 إلى 0.002154 بالوحدة نفسها.
   النتيجة مشروطة باختيار النافذة واستقلال المسارات وضآلة الانجراف.
4. لإعادة التجربة شغّل `python examples/argon_diffusion.py` مع LAMMPS.
   اختر **LAMMPS · diffusion replicas** وحدّد ملفات المجلد
   `argon-replicas/samples` الخمسة معًا. اربط كل ملف بالبذرة المبيّنة في
   اسمه، وأدخل خطوة 2 فيمتوثانية، والفاصلين 5 و20 بوحدة الإطار.
   راجع الانجراف وفسّر سبب اختيار النافذة قبل الحساب.
   [التفاصيل والقيود](STUDIO_ANALYSIS.md#self-diffusion-from-independent-paths).

## أنشئ تمرينًا حسب التخصّص

1. افتح **Classroom** ثم **Create**. اختر **Protein structure** لدراسة بروتين
   اليوبيكويتين، أو اختر الكيمياء الكمّية أو الديناميكا الجزيئية أو فيزياء السوائل.
2. حدّد الإعداد وعدد الطلبة من 1 إلى 30 وعدّل سؤال التفسير. اضغط
   **Create assignment** ثم **Try as student** للتجربة. للتوزيع، اختر
   **Download assignment** واحتفظ بالملف الأصلي وأعطِ كل طالب رقمًا مختلفًا.
3. يفتح الطالب **Solve** ثم **Open assignment**، ويختار رقمه ويجيب عن
   السؤالين الحسابيين ويختار التفسير ويشرح استنتاجه. يضغط **Download response**
   ويعيد الملف للأستاذ عبر القناة المتفق عليها.
4. في **Review**، افتح ملف الواجب الأصلي ثم اختر **Import responses**.
   راجع الشرح بنفسك واكتب ملاحظاتك واضغط **Export feedback** لكل طالب.

في النسخة الأولى بحدّ 0.8 نانومتر، تبلغ المسافة بين ذرتَي الكربون ألفا في
الموضعين 1 و16 نحو 0.551 نانومتر. يتحقّق شرط التلامس في هذه البنية وحدها.
هل تكفي لقطة واحدة لمعرفة مدّة التلامس في المحلول؟ هذا ما يناقشه الطالب.

احفظ الملفات قبل إعادة تحميل الصفحة. لا يطلب البرنامج أسماء ولا يرسل الإجابات
تلقائيًا. التصريح بالمساعدة اختياري ولا يؤثّر في التصحيح. راجع
[دليل التمارين ومصادر البيانات](CLASSROOM.md).

## اجمع الجزيئات والنتائج في مشروع

اختر الجزيء ثم افتح **Projects**. اكتب اسم الدراسة، مثل *طيف الماء*،
واضغط **Create project**. يحفظ **Add current molecule** الإحداثيات الحالية
بالنانومتر مع مصدرها. اكتب ملاحظاتك في **Research notes** واضغط **Save changes**.
من نتيجة مكتملة اختر **Add to project**، حدّد المشروع ثم اضغط **Link run**.
يفتح **Open result** النتيجة بعد فحص بصمتها دون إعادة الحساب.

في النسخة المثبتة، شغّل Studio بنفس مجلد `--output`. احتفظ بمجلدات النتائج
الأصلية وذاكرة PubChem المحلية. يصدّر **Export record** ملاحظاتك الخاصة
والبنى وروابط النتائج في ملف JSON. تحتاج إلى المجلد كاملًا للنسخ الاحتياطي.
في معاينة HTML تختفي المشاريع عند تحديث الصفحة.
[تفاصيل الحفظ والحدود](STUDIO.md#organize-a-project).

## قارن حسابين

اربط نتيجتَي [تمرين الماء](CLASSROOM.md#optional-live-water-lab) في مشروع واحد.
اختر STO-3G في **Run A** و6-31G في **Run B**، ثم اضغط **Compare runs**.
يحسب البرنامج الفرق بطرح A من B. في المثال انخفض أصغر عدد موجي بنحو
433.039 سم⁻¹. اضغط **Swap A and B** لترى كيف تنعكس الإشارة.
لا يكفي ترتيب القيم وحده لتحديد حركة الذرات. جرّب سؤال
**Practice interpreting this comparison** ثم صدّر الجدول أو التقرير.
يمكنك أيضًا مقارنة الطاقة والقوى عند ثبات البنية ومجموعة الأساس في حسابَي
RHF متوافقين. [الشروط والحدود](STUDIO.md#compare-two-runs).

## تابع عملك في اليوم التالي

- للباحث، شغّل Studio من المجلد نفسه أو حدّد مجلد النتائج السابق
  باستخدام `--output`. افتح **Results** وابحث باسم المركّب أو المحرّك
  أو رقم التشغيل. تُفتح الرسوم والملفات مجددًا دون إعادة الحساب.
  عند تحديث الصفحة أثناء الحساب، أبقِ الطرفية مفتوحة. إيقاف المحرّك
  لا يسمح بإكمال الحساب من حيث انقطع.
- عند فتح نتيجة جديدة، يفحص البرنامج بصمتَي الطلب والنتيجة.
  يظهر بجانب النتائج الأقدم **Older · no checksum** لغياب هاتين البصمتين.
  احتفظ بمجلد التشغيل كاملًا.
- للطالب، اضغط **Save draft** قبل المغادرة ثم **Solve → Open draft**.
  سلّم الإجابة المكتملة عبر **Download response**.
- للأستاذ، اضغط **Save review** ثم **Review → Open review** للمتابعة.
  هذا الملف غير مشفّر ويحوي الإجابات والإفصاحات والملاحظات لكل الطلاب.
  احتفظ به في مكان خاص وشارك مع كل طالب ملف ملاحظاته الفردي فقط.

## أعد حساب طيف الماء بنفسك

في بيئة Python على Linux ومن مجلد المشروع، ثبّت المتطلبات ثم افتح Studio.

```bash
python -m pip install ".[rdkit,pyscf,vibrations]"
kidepolku studio --offline --output studies
```

اختر **Classroom → Create → Quantum chemistry** ثم **Create assignment**
و**Try as student**. اضغط **Review STO-3G** وراجع الإعدادات ثم **Run calculation**.
عُد عبر **Back to Classroom** وكرّر الخطوات مع **Review 6-31G**.
يحسب البرنامج ترددات الماء بمحرك PySCF، ويعرض الفروق عن القيم المطبوعة.
استخدم الأرقام المطبوعة للإجابة حتى تبقى شروط التمرين موحّدة للجميع.
حساب المحرّك اختياري ويتطلب النسخة المثبتة. لا ينتقل نص إجابتك إلى المحرّك.

## اختبر فهمك من دون كتابة كود

افتح **Learn** وحدّد الذرّات بالترتيب، ثم اضغط **Check answer** لترى تفسير
الإجابة. بعد الأسئلة الخمسة اختر **See practice report** ثم **Save printable report**.
يمكنك فتح الملف في المتصفّح وطباعته. احفظه قبل بدء محاولة أخرى أو إعادة تحميل الصفحة.

الإفصاح عن المساعدة اختياري ولا يغيّر الدرجة. إذا ذكرت أنّك استعنت بالذكاء
الاصطناعي في سؤالين وأجبت بأنّك لم تستعن به في الثلاثة الأخرى، يظهر 40%
من الأسئلة. لا تقيس النسبة حجم ما كتبه الذكاء الاصطناعي. إذا تركت إجابة
الإفصاح فارغة يحجب البرنامج النسبة. لا يستطيع اكتشاف الاستخدام الخارجي.

للباحث، افتح نتيجة مكتملة من **Results** واختر **AI disclosure**.
احفظ الملف مع **Result + provenance**. تربط البصمة الإفصاح بتلك النتيجة
وتبقى صحّة التصريح مسؤولية صاحبه. [دليل المدرّس وحدود التقارير](LEARN.md).

## حسّن الهندسة وافحص الاهتزازات

من مجلد المشروع ثبّت `python -m pip install ".[vibrations,pyscf]"`.
يتابع حساب الاهتزازات من البنية المحسّنة بالمحرّك وطريقة الحساب نفسيهما.

```pycon
>>> from kidepolku import Substance, PySCF
>>> water = Substance("water").quantum(method="RHF", basis="STO-3G", charge=0, multiplicity=1)
>>> optimized = water.optimize(backend=PySCF())
>>> print(optimized.energy_change)
>>> modes = optimized.frequencies()
>>> print(modes.wavenumbers, modes.warnings)
```

انخفضت طاقة الماء في هذا المثال بمقدار 7.451332 كيلوجول لكل مول.
بلغت الأعداد الموجية المحسوبة 2170.05 و4140.01 و4391.07 سم⁻¹.
القيمة السالبة ترمز إلى تردد تخيّلي يستدعي فحص البنية حتى لو اكتمل التحسين.
هذه قيم توافقية محسوبة تعتمد على النموذج. يدعم المسار المشترك جزيئًا متعادلًا
في حالة مفردة من 2 إلى 12 ذرة. راجع [الطريقة وحدود المقارنة](VIBRATIONS.md).

## شاهد حركة الذرّات واحسب شدّة خطوط الطيف

تابع مثال الماء السابق. يعرض أمر المقارنة المحرّكات التي تدعم الطريقة
والمجموعة المختارتين دون تشغيل أيّ منها. في هذا المثال يظهر PySCF وPsi4.
يحتاج حساب الترددات إلى 18 حسابًا إضافيًا بعد تحسين الهندسة، ويحفظ
العزم الكهربائي في كل موضع. يستخدم حساب الطيف القيم المحفوظة مباشرةً.

```pycon
>>> for option in water.engines_for("infrared"):
...     print(option.engine, option.workload, option.reason)
>>> spectrum = modes.infrared_spectrum()
>>> print(spectrum.intensities)
>>> print(spectrum.plot())
```

أعطى PySCF شدّات 7.238 و44.287 و29.973 كيلومترًا لكل مول بترتيب
العدد الموجي تصاعديًا. في Studio اختر **Water** ثم **Optimize + IR spectrum**
ثم **Compare engines**. اختر الإعدادات وراجعها قبل التشغيل. اضغط على
خط الطيف ثم **Play mode** لترى حركة الذرّات. الحركة مكبّرة وبطيئة للعرض فقط.
[الطيف التوافقي المحسوب](INFRARED.md) يتأثر بالنموذج ولا يمثّل قياسًا تجريبيًا.

## استورد ملفًا وحرّك ذرّة واحسب النتيجة

اضغط **Import file** واختر ملفًا يشمل ذرّات الهيدروجين.
لملف XYZ اختر أنغستروم أو نانومتر. يستخدم البرنامج الأنغستروم لملفات
MOL وSDF ثلاثية الأبعاد بصيغة V2000 ولملف PDB يحتوي على وحدة واحدة (residue).
اختر رقم السجل إذا كان ملف SDF يضم أكثر من بنية، واحسم المواقع البديلة
في PDB قبل الاستيراد. راجع [حدود الملفات](STUDIO.md#local-coordinates-and-editing).
حدّد ذرّة ثم اضغط **Edit atom**.
اسحب الذرّة المميّزة أو اكتب إحداثياتها الثلاثة بالنانومتر. يحفظ
**Apply to copy** نسخة جديدة، ويعيد **Undo** النسخة السابقة.
يصدّر **Save XYZ** ملفًا بالنانومتر. اختر الوحدة نفسها عند فتحه.

تدعم النسخة المحلية حسابات الجزيء المعزول من 2 إلى 64 ذرّة من
H وC وN وO وF. تأكّد من التعادل والحالة الإلكترونية المفردة.
عند غياب الروابط من الملف يقدّر البرنامج الخطوط بين الذرّات.
راجع البنية وترتيب الروابط بنفسك.
تبقى هوية PubChem للأصل، وتُحفظ التعديلات في سجلّ مستقل.

للتجربة من مجلد المشروع ثبّت `python -m pip install ".[rdkit,tblite]"`.
يمكنك تشغيل الحساب من الواجهة أو كتابة هذه الأسطر بعد حفظ الملف.

```pycon
>>> from kidepolku import Molecule, TBLite, nm
>>> molecule = Molecule.from_file("geometry-nm.xyz", unit=nm)
>>> study = molecule.quantum(method="GFN2-xTB", charge=0, multiplicity=1)
>>> result = study.run(backend=TBLite())
>>> print(result.energy_kind, result.energy)
```

يدعم **tblite** طريقتي GFN1-xTB وGFN2-xTB. يعرض **MOPAC** حرارة
التكوّن بطريقة PM7. لا تقارنها بالطاقة الإلكترونية الكلّية.
مسار **ORCA 6** تجريبي ويحتاج إلى نسخة مرخّصة لاختباره فعليًا.
إذا ظهر عزم كلي كبير في حساب xTB لجزيء معزول، يتوقف البرنامج
لمراجعة القوى. راجع [الاختبارات والحدود](MOLECULAR_ENGINES.md).

لحساب البنية الثانية في [ملف الماء](../examples/water.sdf)، ثبّت إضافة
RDKit وتأكد من توفر الأمر `psi4` في الطرفية. شغّل المثال من مجلد `examples/`.

```pycon
>>> from kidepolku import Molecule, Psi4
>>> water = Molecule.from_file("water.sdf", record=2)
>>> study = water.quantum(method="RHF", basis="STO-3G", charge=0, multiplicity=1)
>>> result = study.run(backend=Psi4())
>>> print(result.energy, result.forces)
```

يحتاج [DFTB+ وQuantum ESPRESSO](NATIVE_SINGLE_POINTS.md) إلى ملفات
معاملات خارجية. اختر طريقة الحساب المناسبة لكل منهما، واحتفظ باسمها
مع النتيجة. تختلف مراجع الطاقة بين هذه الطرق.

## ابحث بالصيغة واختر البنية من الرسم

ثبّت إضافة `rdkit` للرسم. يُرسل البحث الجديد الصيغة إلى PubChem.
انتبه إلى الفرق بين `CO` و`Co`. قد تشمل النتائج متماكبات وأيونات ونظائر
ومركّبات متعددة المكوّنات.

```bash
kidepolku search --formula C8H10 --html isomers.html
kidepolku search --formula H2O --html water.html
```

افتح الملفين في المتصفح. قارن مواضع المجموعتين في أشكال الزايلين الثلاثة
مع الإيثيل بنزين. في صفحة الماء اختر **Choose structure** للماء العادي
برقم 962 ثم **Save selection**. ضع ملف JSON في مجلد عملك. يعرض زر
**Python** أمثلة لاختيارك. احتفظ بنسخة البحث المحلية للتحقق من الهوية.

```pycon
>>> from kidepolku import Ligand, CP2K
>>> hits = Ligand.search(formula="C8H10", offline=True)
>>> print(hits)
>>> water = Ligand.from_selection("kidepolku-962.json")
>>> study = water.quantum(
...     confirm_cid=962,
...     seed=42,
...     method="PBE",
...     basis="DZVP-MOLOPT-GTH",
...     charge=0,
...     multiplicity=1,
... )
>>> print(study.translate(backend=CP2K()))
```

تتم قراءة الاختيار دون اتصال بمقارنته بملفّي PubChem المحفوظين.
راجع المعرّف والشحنة وحالة الإلكترونات قبل التشغيل. بعد إعداد
[CP2K وملفات بياناته](CP2K.md) استخدم `result = study.run(backend=CP2K())`
لحساب طاقة جزيء متعادل معزول والقوى عند هندسة ثابتة. تتوفر تفاصيل
[البحث والقيود](COMPOUND_SEARCH.md) بالإنجليزية.

## اختر المركّب قبل المحاكاة

قد يعيد الاسم الواحد مخاليط أو متماكبات تشترك في الصيغة. يعرض البحث اسم
IUPAC والشحنة وInChIKey ومعرّف CID. لا يختار البرنامج أول نتيجة تلقائيًا.
يُرسل البحث الاسم إلى PubChem عند غيابه عن الذاكرة المحلية.
يمكنك فتح ملف HTML دون اتصال. ثبّت إضافة `rdkit` لرؤية الرسومات.
جرّب تصفية صفحة الزايلين بكتابة `C8H10` لمقارنة مواضع المجموعتين على الحلقة.

```bash
kidepolku search xylene --html xylene.html
kidepolku search caffeine --exact
kidepolku search caffeine --page 2 --details
```

```pycon
>>> from kidepolku import Ligand
>>> hits = Ligand.search("xylene")
>>> print(hits)
>>> for hit in hits.matches:
...     print(hit.cid, hit.iupac_name, hit.formula, hit.inchikey)
>>> para = hits.choose(cid=7809)
```

اختر المعرّف الظاهر في الصفحة فقط بعد مراجعة البنية. في الفحص المحلي كان
الزايلين أورثو برقم 7237 وميتا برقم 7929 وبارا برقم 7809. استخدم
`exact=True` لمطابقة الاسم الكامل أو أحد مرادفاته، و`page=2` لطلب
الصفحة التالية، و`offline=True` لقراءة صفحة محفوظة. يُسجَّل اختيارك
وبصمتا قائمة المعرّفات والخصائص عند التحضير.
راجع [البحث والتحقّق](COMPOUND_SEARCH.md).

## من اسم الجزيء إلى محاكاته في الماء

ثبّت الإضافة `openff`. يرسل البحث الأول الاسم إلى PubChem. افحص
الصيغة والشحنة والبنية، ثم أكّد الرقم 2519 للكافيين المتعادل.
يستعمل هذا المثال جزيئًا واحدًا في ماء TIP3P وشحنات Gasteiger
مع معاملات Sage بصورة استكشافية.

```pycon
>>> from kidepolku import Ligand, OpenMM, K, fs, g_per_cm3, mol_per_liter, ps
>>> hits = Ligand.search("caffeine")
>>> print(hits)
>>> compound = hits.choose(cid=2519)
>>> print(compound.cid, compound.formula, compound.charge, compound.smiles)
>>> solution = compound.dissolve(
...     confirm_cid=2519,
...     solvent="water",
...     charges="Gasteiger",
...     concentration=0.1 * mol_per_liter,
...     density=1 * g_per_cm3,
...     seed=42,
... )
>>> run = solution.simulate(
...     temperature=300 * K,
...     duration=5 * ps,
...     sample_every=50 * fs,
...     backend=OpenMM(),
... )
>>> print(run.water_count, run.atom_count, run.concentration, run.density)
>>> print(run.directory, run.minimization.status)
>>> print(run.diagnose("temperature"))
```

يحتوي الصندوق على 544 جزيء ماء و1656 ذرة إجمالًا. يعرض البرنامج الكثافة
الفعلية بعد تقريب عدد جزيئات الماء. يشمل السجل بداية التسخين، وقد يحجب
البرنامج تقدير عدم اليقين إذا تغيّر المتوسط أو قلّ عدد العيّنات المستقلة.
تحديد التركيز هنا اختيار لبناء الصندوق، ولا يثبت الذوبانية أو الاتزان.

لحساب الشحنات عبر AmberTools، غيّر الاختيار في `dissolve` إلى
`charges="AM1-BCC"`. يجب أن يجد النظام برنامجي `antechamber` و`sqm`.
افحص الشحنات الخام والمطبّقة في `ambertools/charges.csv`. يتوقّف التشغيل
عند فشل حسابها. يمكنك اختيار أي من طريقتي الشحن مع أي من المحرّكين.

لتشغيل المحلول عبر GROMACS، ثبّت `gmx` والإضافة `mdanalysis`.
يظلّ OpenMM مطلوبًا لتحضير الصندوق وفحص الطاقة والقوى عند بداية
مسار GROMACS ونهايته.

```pycon
>>> from kidepolku import GROMACS
>>> run = solution.simulate(
...     temperature=300 * K, duration=5 * ps, sample_every=50 * fs, backend=GROMACS()
... )
>>> print(run.engine, run.trajectory, run.temperature[-1])
```

يستخدم OpenMM ديناميكا لانجفان ويستخدم GROMACS إعادة ضبط السرعات،
لذلك تختلف المسارات. اقرأ `run.trr` مع `run.tpr` في GROMACS. لا يحتوي
الملف على عدّادات العبور المطلقة، فتقتصر `run.read_trajectory()` هنا
على ملف DCD الموثّق من OpenMM. يشرح [دليل المحلول](SOLUTION.md)
التثبيت واستخدام هندسة xTB وفروق القياس.

### الملح والضغط وبنية الماء

أضف `nacl_pairs=1` إلى `dissolve` لإضافة زوج واحد من NaCl. يمكن إضافة
صفر إلى خمسة أزواج. للأنيون الأحادي مثل الأسيتات اطلب `counterion="Na+"`
وللكاتيون الأحادي اطلب `counterion="Cl-"` مع `charges="Gasteiger"`.
دعم AM1-BCC هنا مقتصر على المذاب المتعادل. لإجراء محاكاة NPT حدّد الضغط
صراحةً. يتطلّب تحليل الماء إضافة `mdanalysis`.

```pycon
>>> from kidepolku import bar, nm
>>> run = solution.simulate(
...     temperature=300 * K,
...     pressure=1 * bar,
...     duration=0.5 * ps,
...     sample_every=50 * fs,
...     backend=OpenMM(),
... )
>>> print(run.pressure[-1], run.volume[-1], run.densities[-1])
>>> water = run.water_structure(
...     edges=[i * 0.01 * nm for i in range(51)],
...     max_distance=0.35 * nm,
...     min_angle_degrees=150,
... )
>>> print(water.rdf.coordination[34], water.hydrogen_bonds[-1])
```

يعرض المثال متوسط عدد ذرّات أكسجين الماء المجاورة ضمن 0.35 نانومتر، وعدد
الروابط الهيدروجينية بين جزيئات الماء في الإطار الأخير وفق الشرط الهندسي.
الكثافة والتركيز المحدّدان يصفان البداية. يتغيّر الحجم في NPT وقد يتذبذب
الضغط اللحظي كثيرًا. مدّة نصف بيكوثانية تكفي لفحص التشغيل فقط.


## من اسم المركّب إلى تحسين هندسته

يرسل البحث الأول الاسم إلى PubChem. راجع الصيغة والشحنة والبنية قبل
تأكيد رقم الأسيتون المتعادل 180. يولّد RDKit هندسة واحدة من SMILES
ثم يعمل xTB محليًا.

```pycon
>>> from kidepolku import Ligand, XTB
>>> compound = Ligand.from_pubchem("acetone")
>>> print(compound.cid, compound.formula, compound.charge, compound.smiles)
180 C3H6O 0 e CC(=O)C
>>> study = compound.quantum(
...     confirm_cid=180, seed=42, method="GFN2-xTB", charge=0, multiplicity=1
... )
>>> result = study.optimize(backend=XTB())
>>> print(result.energy_change)
-12.6577684606 kJ/mol
```

افتح `result.directory / "optimized.xyz"` للإحداثيات بوحدة الأنغستروم.
يمكنك استخدام `result.quantum(method="RHF", basis="6-31G")` لحساب جديد
على الهندسة نفسها. راجع [دليل التثبيت والتشغيل دون اتصال](XTB.md).
انخفاض الطاقة لا يضمن العثور على أقل طاقة ممكنة للجزيء.

## حساب الطاقة الكمّية لجزيء

استخدم `kidepolku doctor` لمعرفة المحركات الموجودة. يعرض أمر
`translate` المدخلات دون تشغيل المحرك، ويستخدم المثال PySCF للحساب.

```pycon
>>> from kidepolku import Substance, PySCF, NWChem
>>> study = Substance("water").quantum(method="RHF", basis="STO-3G", charge=0, multiplicity=1)
>>> print(study.translate(backend=NWChem()))
>>> result = study.run(backend=PySCF())
>>> print(result.energy)
-196815.495222 kJ/mol
>>> result.export_csv(result.directory / "results.csv")
```

غيّر المحرك إلى `backend=NWChem()` لتكرار الحساب نفسه. يعطي المثال طاقة
إلكترونية كلية وقوى لنوى ثابتة في جزيء معزول مغلق الغلاف. راجع
[التثبيت والأسماء المتاحة وملفات XYZ](QUANTUM.md). تختلف هذه الطاقة عن
طاقة مجال القوى الكلاسيكي. في الديناميكا الكلاسيكية يمكن كتابة
`simulation.run(duration=0.1 * ps, backend=OpenMM())` إذا كانت المحاكاة
متوافقة والمدة تساوي عددًا صحيحًا من الخطوات. اختر المدة أو عدد الخطوات.

## من الاسم الإنجليزي إلى النتيجة

ثبّت إضافة OpenFF. يوضح [دليل التشغيل](NAMED_STUDIES.md) متطلبات كل محرك وكيفية مقارنة النتائج.

```pycon
>>> from kidepolku import OpenMM, Substance
>>> study = Substance("ethanol").single_point(seed=42)
>>> print(study.parameters)
>>> point = study.run(backend=OpenMM())
>>> print(point.energy)
47.9009617325 kJ/mol
```

يمكن تغيير المحرك إلى `LAMMPS()` أو `GROMACS()` لحساب طاقة الجزيء المعزول وقواه.
يدعم المسار أيضًا الاسم `(S)-butan-2-ol`. راجع الشحنة ونموذج القوى قبل التشغيل.
لا يدعم هذا المثال محاكاة الإيثانول السائل. لتجربة الأرجون القصيرة استخدم
`run.diagnose("temperature")` مع المحركات الثلاثة. في محاكاة الأرجون الجديدة عبر
OpenMM يمكنك قراءة المسار مباشرة باستخدام [`run.read_trajectory().unwrap()`](OPENMM_HANDOFF.md).

## ما المتاح اليوم وما شروط الاستخدام؟

يمكنك اختيار إعداد الأرجون الجاهز أو تحديد المعاملات بنفسك. تتيح المحركات
LAMMPS وOpenMM وGROMACS مقارنة الأرجون الكلاسيكي في ظروف NVE.
يعمل تصحيح FH2 للأرجون واختبارا النيون الصغيران على LAMMPS.
يختبر M1 زوجًا من الذرات ويضيف M3 التفاعل الثلاثي الكلاسيكي.
يتوفر أيضًا مثال البروتين 1UBQ في الماء عبر OpenMM بعد المراجعة.
يمكن الآن تسجيل موتر الضغط للنموذجين. تتوفر تجربة ضغط مستقلة مصغّرة.
لم تكتمل الحملة الكاملة بعد، وما زال حساب لزوجة غرين–كوبو ضمن الخطة.

تخضع شيفرة Kidepolku لرخصة [Apache-2.0](../LICENSE). إضافة Ne₃ خارجية
وتحتفظ برخصتها GPL-2.0-only. لا تتضمنها الحزمة ولا تغيّر ترخيصها.
تخضع [بيانات النيون ووثائقها](https://doi.org/10.5281/zenodo.22110423)
لرخصة CC BY 4.0 مع نسبها إلى صاحبها كما يوضح ملف [NOTICE](../NOTICE).
تحتفظ سجلات RCSB PDB وAlphaFold DB وUniProtKB وPubChem بتراخيص مصادرها.

## متاح الآن · جهّز محاكاة للأرجون في خمس دقائق

افتح مجلد المشروع الذي يحتوي على `pyproject.toml` وثبّت الحزمة مرة واحدة بالأمر `python -m pip install .` في بيئة Python 3.11 أو أحدث. نفّذ المقاطع بالترتيب في دفتر واحد أو ملف واحد. بعد التثبيت، تعمل الخطوات الأربع الأولى دون إنترنت ودون تثبيت LAMMPS.

### ١. حدّد وحدة الخطوة الزمنية

```python
from kidepolku import fs, ps

step = 2 * fs
print(step.to(ps))  # 0.002 ps
```

### ٢. وزّع 216 ذرة متعادلة

```python
from kidepolku import Atom, Box, System, e, g_per_mol, nm

argon = Atom("Ar", mass=39.948 * g_per_mol, charge=0 * e)
box = Box.cubic(2.2 * nm)
system = System.from_atoms([argon] * 216, box).on_grid((6, 6, 6))
print(system.inspect())
```

تأكد أن عدد الذرات 216 وأن الشحنة الكلية `0 e`. تكرار الذرة وحده يضع الذرات كلها في المكان نفسه. توزّعها الشبكة على مواضع بداية مختلفة.

### ٣. افحص الإعداد الجاهز وجرّب تغيير معامل واحد

```python
from kidepolku import LennardJones

potential = LennardJones.for_substance("argon")
print(potential.parameters)
print(potential.source)
variant = potential.with_parameters(cutoff=0.9 * nm)
print(variant.overrides)
```

يوفّر [الإعداد الجاهز](PRESETS.md) المعادلة ومعاملاتها. تحتفظ النسخة بالمصدر وتسجّل التعديل. سنستخدم الأصل في الخطوة التالية. لتجربة مسافة قطع أكبر، اكتب `potential=variant` مكان `potential=potential`.

### ٤. افحص الإعداد واكتب ملفات الإدخال

```python
from kidepolku import K, LAMMPS, NVT, Simulation

simulation = Simulation(
    system=system,
    ensemble=NVT(temperature=85 * K),
    timestep=step,
    seed=42,
    potential=potential,
)
report = simulation.check()
print(report)
if report.status != "ok":
    raise ValueError("Review the findings before continuing.")

backend = LAMMPS()
plan = backend.prepare(simulation, steps=20_000)
print(plan.directory)
```

افتح المجلد الذي طبع البرنامج مساره. ستجد `in.lammps` و`system.data` و`provenance.json`. جهّزنا المدخلات فقط. يتوقف هذا المثال حتى عند ظهور تحذير. **ظهور [OK] لا يثبت وصول النظام إلى الاتزان أو صلاحية النموذج.**

## اختياري · شغّل المحاكاة محليًا واربط ادعاءً بنتيجة

بعد [تثبيت LAMMPS](RESEARCHER_QUICKSTART.md) من مصدر موثوق والتأكد من توفر الأمر `lmp`، نفّذ `print(measure())` بعد تعريف الدالة التالية. سيظهر مسار ملف `study.json` في مجلد جديد للتجربة.

```python
from kidepolku import Experiment


def measure():
    run = simulation.run(steps=20_000, backend=backend)
    result = run.temperature
    print(result)
    if result.uncertainty is None:
        raise ValueError("Review the sampling and run longer.")
    study = Experiment(
        question="What was the mean sampled temperature?",
        hypothesis="The mean is near 85 K.",
        simulation=simulation,
        run=run,
    )
    study.add_result(result)
    claim = f"The sampled mean was {result.value} ± {result.uncertainty}."
    study.add_claim(claim, evidence=[result])
    print(study.check())
    return study.export_provenance(run.directory / "study.json", run)
```

يستبعد البرنامج افتراضيًا أول 20% من الخطوات ثم يقدّر الخطأ المعياري من متوسطات مجموعات متتالية من القراءات. تحقّق من استقلال المجموعات. يستند الادعاء إلى نتيجة هذه التجربة وحدها ولا يُثبت أن النظام بلغ الاتزان.

## فحص الارتباط الزمني والانجراف في سلسلة محفوظة

**التشخيص يحذّر من المشكلات ولا يثبت الاتزان.** يبقى تقدير الكتل السابق دون تغيير.
لتحليل تجربة الأرجون ذات الخطوة 2 فيمتوثانية، استدعِ
`review_pressure("argon-run/log.lammps")` مع مسار السجل الفعلي.
لا تحتاج إلى تشغيل المحرّك لقراءة السجل.

```python
from kidepolku import MPa, diagnose, fs, parse_thermo


def review_pressure(log, *, discard=0):
    rows = parse_thermo(log)
    pressure = [row.pressure.to(MPa) for row in rows]
    times = [row.step * 2 * fs for row in rows]
    report = diagnose(pressure, times=times, discard=discard)
    print(report)
    print(report.g, report.effective_sample_size, report.autocorrelation_time)
    for half in (report.first_half, report.second_half):
        print(half.mean, half.corrected_sem)
    return report
```

في تجربة أرجون من 20 ألف خطوة، حُفظت قراءة كل عشر خطوات. أعطت القراءات الـ2001
ضغطًا قدره 7.4759 ± 1.2921 ميغاباسكال. إذا قررت استخدام نافذة التجربة السابقة،
فإن `review_pressure("argon-run/log.lammps", discard=401)` يستبعد صراحةً
الخطوات من 0 حتى 4000. أعطت القراءات الـ1600 المتبقية 7.2881 ± 1.2904 ميغاباسكال،
بمعامل عدم الكفاءة الإحصائية g يساوي 22.45 وعدد فعّال 71.26. كان الخطأ المعياري
الساذج 0.2723 ميغاباسكال فقط. هذه نتائج تجربة واحدة.

- مرّر إلى `diagnose` قياسات عددية بوحدات متوافقة مع أزمنتها، أو حدّد فاصلًا
  منتظمًا مثل `interval=20*fs`. تحدّد القراءة الأولى وحدة النتائج. يرفض الفحص
  القيم غير المحدودة والسلاسل غير المنتظمة والنوافذ الثابتة، ويشترط بقاء 100 قراءة على الأقل.
- في كل نافذة نطرح المتوسط، ونقسم مجموع جداءات الانحرافات لكل تأخر زمني على
  مجموع مربعات الانحرافات في النافذة. نجمع من التأخر الأول ونتوقف قبل أول حدّ
  غير موجب بعد التأخر الثالث. تشمل الطريقة أثر طول السلسلة المحدود.
  نحسب `g = max(1, 1 + 2 * sum)` والعدد الفعّال N/g وزمن الارتباط
  `(g - 1) * interval / 2` دون التأخر الصفري.
  الخطأ الساذج `naive_sem` للمقارنة فقط، ونضربه في √g للحصول على `corrected_sem`.
- استخدم `report.uncertainty` عند عرض النتيجة. يُحجب عند وجود تحذير حتى لو توفّرت
  تقديرات تشخيصية. لكل نصف قيمة g خاصة به. إذا تجاوز فرق المتوسطين ضعف الجذر التربيعي
  لمجموع مربعي الخطأين المصحّحين، يظهر تحذير باحتمال الانجراف. يهمل هذا الفحص
  التغاير بين النصفين. إذا كان الفرق المعياري يتبع توزيعًا طبيعيًا معياريًا، فإن احتمال
  تجاوز الحدّ في الاتجاهين ينخفض من 31.73% عند خطأ واحد إلى 4.55% عند خطأين.
  هذه قيم تقريبية لأننا نقدّر الخطأ من البيانات. مع البذور من 0 إلى 999 و4096 قراءة
  لكل سلسلة، انخفضت الإنذارات الكاذبة من 30.1% إلى 4.6% للضوضاء الغاوسية المستقلة،
  ومن 31.1% إلى 4.9% لسلاسل AR(1) المستقرة عند ρ = 0.8. قد يفوت الحدّ الأعلى
  تغيّرات صغيرة. ما زال فحص العدد الفعّال يحجب عدم اليقين في اختبار البداية العابرة.
  يُحجب الخطأ أيضًا إذا قلّ العدد الفعّال في أي نافذة عن 20 أو بلغ الجمع حدّ التأخر
  (الأصغر من نصف طول النافذة و4096). قد يفوت الفحص ارتباط بطيء أو بقاء النظام في حالة واحدة.
- لا تُحذف أي قراءة تلقائيًا. مع `suggest_discard=True` يعرض `report.suggested_discard`
  فهرس بداية مقترحًا يبدأ عدّه من الصفر أو `None`. يفحص البرنامج بدايات من 0% إلى 75%
  من النافذة بخطوات 5%، ويختار أكبر عدد فعّال بين النوافذ التي لم تُطلق تحذيرات.
  قد يختار فترة هادئة بالمصادفة. القرار للباحث قبل إعادة الفحص بتحديد عدد القراءات المستبعدة في `discard`.
  يسجّل `report.provenance` الطريقة وحدود النوافذ، بما فيها البداية ودون النهاية.

## جمع التجارب ذات البذور المستقلة

استخدم مجلدات Kidepolku المكتملة لمحاكاة LAMMPS المحلية بجهد LJ الكلاسيكي
وسرعات ابتدائية مولّدة ببذرة في NVT أو NVE. مثال للاستخدام
`review_replicas(["argon-41", "argon-42", "argon-43"], "replicas.json")`.
احتفظ بترتيب المجلدات. يسجّل ملف JSON بصمات الملفات والبروتوكول والبذور والقيم
ووحداتها وتشخيص V05 والتحذيرات وقرارات الاستبعاد. يمكنك إعادة التحقق دون تشغيل
المحاكاة باستخدام `ReplicaResult.recheck("replicas.json", folders)`.

```python
from kidepolku import MPa, Replica, ReplicaResult, combine_replicas


def review_replicas(folders, manifest):
    runs = [Replica(d, "pressure", MPa, start_step=2000) for d in folders]
    result = combine_replicas(runs)
    print(result.mean, result.sem, result.interval95)
    print(result.typical_within_sem, result.outliers, result.warnings)
    result.export_provenance(manifest)
    return ReplicaResult.recheck(manifest, folders)
```

في مثال الأرجون أعلاه استخدمنا البذور 41 و42 و43 مع 10 آلاف خطوة وقراءة كل عشر
خطوات. أعطت النافذة من 2000 إلى 10000 شاملة الطرفين 801 قراءة لكل تجربة.
كانت المتوسطات 8.5697 و6.2981 و10.1786 ميغاباسكال. بلغ المتوسط العام 8.3488،
والخطأ المعياري بين التجارب 1.1256، وفاصل Student عند 95% من 3.5056 إلى
13.1920، ووسيط الأخطاء المصححة داخل التجارب 1.8684 ميغاباسكال.
**هذه نتائج وصفية فقط.** انخفض العدد الفعّال في أحد النصفين لكل تجربة وظهر
احتمال انجراف للبذرة 43. الوسيط تشخيصي حتى عندما يحجب V05 عدم اليقين النهائي.

- اختر الضغط أو الحرارة أو الطاقة الكامنة أو الحركية أو الكلية بوحدة واحدة صريحة.
  يجب تطابق النظام والجهد والمجموعة الإحصائية والحرارة والخطوة الزمنية وطول
  التشغيل وإعدادات المحرّك والإصدارات وأوامر الإدخال والكمية وبداية النافذة.
  يُسمح باختلاف بذرة السرعات. يجب تطابق ملف النظام المشترك. تُرفض البذور أو بصمات
  المخرجات أو السلاسل المكرّرة والفجوات حتى لو طلبت استبعاد التجربة. تفترض المقارنة
  موثوقية الملفات الأصلية ولا تثبت استقلال الأعداد العشوائية.
- يبدأ الفحص من الصفر افتراضيًا. يختار `keep_every=2` قراءة من كل قراءتين بعد
  التحقق من اكتمال السجل. يجب بقاء طرفي النافذة. يمكن اختلاف عدد القراءات مع
  تطابق مدة المحاكاة. لكل تجربة مُحتفظ بها الوزن نفسه.
- يلزم تكراران على الأقل. نقسم الانحراف المعياري للعينة من متوسطات التجارب
  على جذر عددها، ونستخدم فاصل Student ثنائي الطرف بدرجات حرية تساوي عددها ناقص
  واحد. يظهر تحذير عند أقل من عشر تجارب. يفترض الفاصل استقلال المتوسطات وتقارب
  تباينها وتوزيعًا طبيعيًا تقريبيًا. قد يضعف الانجراف أو الاستبعاد الانتقائي التغطية.
- عند توفر ثلاث تجارب على الأقل نقارن كل متوسط بمتوسط البقية قبل أي استبعاد.
  نقسم الفرق المطلق على الانحراف المعياري للبقية مضروبًا في جذر `1 + 1/m`،
  حيث m عدد البقية. تظهر إشارة عند تجاوز 3، ومنها فرق غير صفري مع تشتت صفري
  للبقية. قد تنذر القاعدة خطأً عند قلة التجارب. لا تُحذف أي تجربة تلقائيًا.
  للاستبعاد المبرّر استخدم `combine_replicas(runs, exclude={43: reason})`
  مع سبب موثق. صدّر القرار الجديد إلى ملف مستقل واحتفظ بالسجل الأصلي.

## اختياري · افحص سجلات من قواعد بيانات عامة

استدعِ `inspect_records()` لجلب السجلات. بعد نجاح الجلب، يمكنك قراءة النسخ المحفوظة محليًا دون اتصال باستدعاء `inspect_records(offline=True)`.

```python
from kidepolku.bio import Ligand, Protein, UniProt


def inspect_records(offline=False):
    protein = Protein.from_rcsb("1UBQ", offline=offline)
    print(protein.inspect())
    print(protein.assets[0].url, protein.assets[0].sha256)
    predicted = Protein.from_alphafold("P0CG48", offline=offline)
    print(predicted.confidence)
    print(UniProt.fetch("P0CG48", offline=offline).name)
    caffeine = Ligand.from_pubchem("caffeine", offline=offline)
    print(caffeine.formula, caffeine.charge, caffeine.has_3d)
```

نتعامل مع [1UBQ](https://www.rcsb.org/structure/1UBQ) و[P0CG48](https://www.uniprot.org/uniprotkb/P0CG48/entry) كمثالين منفصلين. الأول سلسلة يوبيكويتين واحدة تضم 76 حمضًا أمينيًا، والثاني بروتين أطول يضم 685 حمضًا أمينيًا. قبل المقارنة، حدّد المواضع المتناظرة بينهما. راجعنا السجلين في 2026-12-19.

- إذا كانت قيمة `missing_residues` هي `None` فلا نعرف ما إذا كانت البنية مكتملة.
- يلخّص متوسط `pLDDT` الثقة المحلية في التنبؤ وقد يخفي مناطق ضعيفة الثقة.
- في PubChem تعبّر `charge` عن الشحنة الشكلية بوحدة الشحنة الأولية `e`. تشير `has_3d` إلى توفّر بنية ثلاثية الأبعاد بحسب بيانات السجل.

راجع حالة البروتنة وتوافق النموذج بشكل منفصل. تنزيل البنية وحده لا يجعلها جاهزة للمحاكاة.

## اختيار المواقع البديلة في الوحدة غير المتماثلة من ملف PDB

ابدأ بملف PDB ذي أعمدة ثابتة يضم نموذجًا واحدًا للوحدة غير المتماثلة. إذا جلبت الملف
من RCSB، استخدم `structure = review_altloc(protein.path)` وراجع البدائل قبل الاختيار.
الإحداثيات بالنانومتر والإشغال كسر من الواحد وعامل B البلوري بالنانومتر المربّع.
تأكد أن عمود B في ملفك يحمل هذا المعنى.

```python
import json
from kidepolku.bio import PDBStructure, restore_atom_records


def review_altloc(path):
    structure = PDBStructure.open(path)
    for site in structure.alternates:
        print(
            site.residue,
            site.residue_name,
            site.atom_name,
            site.altloc,
            site.occupancy,
            site.b_factor,
            site.position,
        )
    return structure


def choose_sites(structure, choice):
    selected = structure.choose_altloc(choice)
    mapping = json.dumps(selected.provenance)
    restored = restore_atom_records(selected.records, json.loads(mapping))
    return selected, restored
```

جرّب المثال الاصطناعي من المجلد الرئيسي للمستودع. يتكوّن مفتاح البقايا من السلسلة
والرقم ورمز الإدراج إن وجد، وفق الصيغة `chain:number[:insertion]`. الحرف الأخير
في `A:7:B` رمز إدراج. اخترنا هنا عمدًا البديل الأقل إشغالًا في كلتا البقيتين.

```pycon
>>> structure = review_altloc("tests/fixtures/trajectory/altloc.pdb")
>>> selected, restored = choose_sites(structure, {"A:7": "B", "A:7:B": "A"})
>>> len(structure.sites), len(structure.alternates), len(selected.sites)
(17, 8, 13)
```

في البقية SER رقم 7، إشغال الذرة CB في الموقع B يساوي 0.40، وعامل B يساوي
0.30 nm²، والإحداثيات `(0.0256, 0.3980, 0.2808) nm`. لاختيار A في كل المواضع
استخدم `structure.choose_altloc("A")`. يجب أن تتوافر العلامة في كل بقية لها بدائل،
وإلا فحدّد اختيارًا لكل بقية. الذرات بلا علامة مشتركة بين البدائل. يجب أن تتطابق
مجموعات العلامات للذرات ذات البدائل داخل البقية الواحدة، وألّا يتجاوز مجموع الإشغال
للذرة الواحدة 1. يبقى الإشغال الجزئي كما هو. يرفض القارئ الإحداثيات المفقودة
والحقول غير الصالحة وتكرار هوية الذرة برسالة `BioError`.

احفظ `selected.records` بصيغة بايتات و`selected.provenance` بصيغة JSON. تسجّل الخريطة
بصمة الملف الأصلي SHA-256 والاختيارات والسجلات المستبعدة ومواضعها. تفحص الاستعادة
بصمتي السجلات المختارة والمستعادة، وتعيد أسطر `ATOM` و`HETATM` الأصلية بايتًا ببايت
بما فيها نهايات الأسطر. احتفظ بالملف الأصلي للترويسة وباقي السجلات.
يتولى الباحث توفير الوحدة غير المتماثلة. تُرفض طلبات توليد التجميع البيولوجي ونسخ التناظر
والملفات متعددة النماذج. لا تشمل هذه الخطوة سدّ الفجوات أو إصلاح البروتين.

## قراءة طوبولوجيا سلسلة من أربع ذرات

شغّل المثال من المجلد الرئيسي للمستودع واختر اسمًا جديدًا لملف الإخراج.
[ملف الاختبار](../tests/fixtures/topology/linear4.json) من إعداد مشروع Kidepolku
بترخيص Apache-2.0. القيم اصطناعية ولم تُعاير لتمثيل نظام فيزيائي.

```python
from kidepolku import Topology


def inspect_topology(path, output):
    topology = Topology.read(path)
    print(topology.counts, topology.total_mass, topology.total_charge)
    for atom in topology.atoms:
        print(atom.id, atom.name, atom.residue_id, atom.mass, atom.charge)
    print(topology.provenance)
    topology.write(output)
    return topology
```

```pycon
>>> example = inspect_topology("tests/fixtures/topology/linear4.json", "copy.json")
```

ترتيب المعرّفات في الملف هو `31, 7, 92, 14`. مجموع الكتل
`10.25 + 11.50 + 12.75 + 13.00 = 47.5 g/mol`، ومجموع الشحنات
`0.500 − 0.250 + 0.125 + 0.625 = +1 e`.

يدعم القارئ حاليًا صيغة JSON الخاصة بـ `kidepolku.linear4.v1` فقط. تحدد قائمة
`chain` بمعرّفات الذرات الموجبة الروابط الثلاث والزّاويتين وزاوية الالتواء الرباعية
الواجب وجودها. عكس ترتيب المسار يصف الحدّ نفسه. يُرفض أي حدّ مفقود أو مكرّر
أو خارج السلسلة. تكتب كل قيمة مع وحدتها. تستخدم الروابط التوافقية nm وkJ/mol/nm²،
والزوايا التوافقية rad وkJ/mol/rad². للالتواء الدوري سعة بوحدة kJ/mol وطور بوحدة
rad ودورية صحيحة موجبة بوحدة `"1"`. استخدم رموز الوحدات كما في الملف. لا يضيف
القارئ قيمًا افتراضية.

يحفظ التصدير المعرّفات والترتيب والقيم والوحدات. قد تتغيّر المسافات وطريقة كتابة الأرقام.
تخصّ بصمة SHA-256 بايتات ملف الإدخال. يقتصر الفحص على الاستيراد المحلي.
راجع V09b لمقارنة بنية الروابط مع ملف PSF وV10 لفحص طاقة كل حد على حدة في OpenMM.

## خمس قواعد لكتابة دراسة

1. اكتب وحدة كل قيمة فيزيائية. استخدم أعدادًا صحيحة للعدّ والبذور.
2. افحص قبل التشغيل واقرأ الإصلاحات المقترحة.
3. اكتب بذرة الأعداد العشوائية صراحةً.
4. اذكر عدم اليقين لكل نتيجة وصرّح بتعذّر تقديره عند نقص البيانات.
5. اربط كل ادعاء بدليل مسجّل في التجربة.

## يعمل اليوم اختياريًا · بروتين 1UBQ في الماء

ثبّت `python -m pip install '.[openmm]'` ثم اجلب 1UBQ واحفظه محليًا مرة واحدة مع اتصال بالإنترنت.

```bash
python -c 'from kidepolku.bio import Protein; print(Protein.from_rcsb("1UBQ").inspect())'
```

راجع [الافتراضات](OPENMM.md) قبل قبول `reviewed=True`. نحتفظ بإحداثيات البقايا 73–76 منخفضة الإشغال، ونستبدل مياه البلورة، ونضيف الهيدروجين عند pH 7 وملح NaCl بتركيز 0.15 مول/لتر. هذه التجربة مخصصة للسلسلة A من 1UBQ فقط.

```python
from kidepolku import NPT, TIP3P, Amber14, K, OpenMM, ProteinSimulation, bar, fs
from kidepolku.bio import Protein


def protein_study():
    sample = Protein.from_rcsb("1UBQ", offline=True)
    study = ProteinSimulation(
        protein=sample,
        force_field=Amber14(),
        water=TIP3P(),
        ensemble=NPT(300 * K, 1 * bar),
        timestep=2 * fs,
        seed=42,
        nvt_steps=100,
        reviewed=True,
    )
    print(study.check())
    run = study.run(steps=350, backend=OpenMM())
    print(run.temperature, run.pressure, run.density, run.potential_energy)
    return run.trajectory
```

بعد المراجعة شغّل `print(protein_study())`. يطبع مسار DCD بوحدة أنغستروم. هذه التجربة قصيرة جدًا لإثبات الاتزان أو استقلال الكتل الإحصائية.

**مخطط للمستقبل** · دعم بنى أخرى. لا يرسل Kidepolku مهام للحواسيب الفائقة.

## قراءة إطارين من ملف DCD بالنانومتر والبيكوثانية

**لا يمكن حاليًا استيراد أي ملف DCD يقدّمه الباحث مباشرة.** لا يحفظ DCD أسماء الذرات.
يتطلب القارئ ملف PDB يحمل هويات الذرات و[ملف مطابقة موثوقًا](../tests/fixtures/trajectory/two.dcd.atoms.json)
من البرنامج الذي كتب المسار، بجانب ملف DCD. يربط ملف المطابقة بصمة SHA-256 للمسار
بترتيب الذرات وبيانات الزمن. نسخ الأسماء من ملف PDB المراد فحصه لا يثبت ترتيبها.
مثال 1UBQ أعلاه لا ينتج ملف المطابقة حاليًا.

من المجلد الرئيسي للمشروع شغّل `python -m pip install -e '.[mdanalysis]'`.
عرّف الدالة التالية ثم استدعِ `read_two_frames()`.

```python
from pathlib import Path
from kidepolku import Trajectory


def read_two_frames(folder="tests/fixtures/trajectory"):
    root = Path(folder)
    trace = Trajectory.open(root / "sites.pdb", root / "two.dcd")
    for frame in trace.frames:
        print(frame.index, frame.step, frame.time, frame.positions[0])
    return trace
```

المسافة بين أول ذرتين في الإطار الأول 10 أنغستروم، أي 1 نانومتر بالضبط.
كتب OpenMM المثال بدءًا من الخطوة صفر، بزمن 1 فيمتوثانية لكل خطوة وفاصل 10 خطوات.
الحقل `time_origin_step` هو رقم أول خطوة محفوظة، وزمن الخطوة صفر هو صفر بيكوثانية.
نحسب الزمن بالبيكوثانية وفق `(time_origin_step + index * stride_steps) * timestep_fs / 1000`.
زمن الإطارين 0 و0.01 بيكوثانية. يرفض القارئ غياب نقطة البداية أو تعارض بيانات الزمن
مع ترويسة DCD. يتحقق من إصدار MDAnalysis المثبّت على 2.11.0 وينسخ كل إطار قبل الانتقال إلى التالي.

لإعادة المقارنة المستقلة شغّل `python -m pip install -e '.[dev,mdanalysis,mdtraj]'`
ثم `python -m pytest -q tests/test_trajectory_units.py::test_mdtraj_reference`.
يعطي MDTraj 1.11.2 الإحداثيات بالنانومتر وفهارس الإطارات لهذا الملف.
يستخدم الاختبار إعدادات التصدير المعروفة للتحقق من الزمن الفعلي.

**مخطط للمستقبل** · دعم ملفات بنية تحمل هويات ذرات يمكن ربطها بترتيب الإحداثيات،
أو إقرار صريح وموقّع بمطابقة الذرات. كلا المسارين غير متاح حاليًا.

## اختيار الذرات ومحاذاتها إلى إطار مرجعي

من المجلد الرئيسي للمشروع شغّل `python -m pip install -e '.[mdanalysis]'`.
عرّف الدالة التالية ثم استدعِ `align_example()`. صُمّم [المثال الاصطناعي](../tests/fixtures/trajectory/rigid.pdb)
المكوّن من ست ذرات لاختبار الهندسة فقط. لا تمثّل الإحداثيات بنية ببتيد واقعية.

```python
from pathlib import Path
from kidepolku import Trajectory


def align_example(folder="tests/fixtures/trajectory"):
    root = Path(folder)
    trace = Trajectory.open(root / "rigid.pdb", root / "rigid.dcd")
    alanine = trace.select(residue_name="ALA", residue_number=7)
    fit = alanine.and_(trace.select(element="H").not_())
    probe = trace.select(residue_name="GLY", atom_name="CA")
    aligned = trace.align(fit, reference=0)
    print(fit.indices, probe.indices)
    print(aligned.frames[1].positions[probe.indices[0]])
    return aligned
```

تحدّد الذرات الأربع غير الهيدروجينية في الألانين رقم 7 المحاذاة، وفهارسها
`(0, 1, 2, 3)`. نطبّق الدوران والإزاحة على جميع الذرات. تبقى ذرة
`CA` في الغلايسين رقم 8، ذات الفهرس `5`، خارج حساب المحاذاة.
في الإطار الثاني يتغير موضعها من `(0.7, 1.0, 0.9)` إلى
`(0.5, 0.5, 0.7)` نانومتر، ويبقى المسار الأصلي محفوظًا.

- طابق الأسماء بدقة. عند جمع شروط في طلب واحد يجب تحققها جميعًا.
  استخدم `and_()` للتقاطع و`or_()` للاتحاد و`not_()` لاختيار الباقي بترتيب البنية.
  مثلًا، يختار `trace.select(atom_name="N").or_(trace.select(atom_name="O"))`
  الذرتين 0 و3. يحفظ `trace.select(indices=[5, 1])` ترتيب القائمة.
  يبدأ ترقيم الفهارس من الصفر، بينما تأتي أرقام الأحماض الأمينية من ملف البنية.
- يرفض البرنامج الاختيار الفارغ والأسماء المجهولة والفهارس المكررة أو غير الصالحة
  واختلاف هويات الذرات. يعتمد ملف DCD على سجلّ المطابقة الموثوق المذكور أعلاه.
  إذا بدّل برنامج التصدير الذرات دون تسجيل ذلك فلا يمكن اكتشاف التبديل من الإحداثيات وحدها.
- اختر ثلاث ذرات على الأقل لا تقع كلها على خط مستقيم. تستخدم خوارزمية Kabsch
  أوزانًا متساوية ودورانًا دون انعكاس وإزاحة. يسجّل `aligned.alignments[-1]`
  الفهارس والهويات والإطار المرجعي والطريقة وتحويل كل إطار.
  عند وجود عدّادات العبور استدعِ `unwrap()` أولًا. لا تحمل الإحداثيات بعد المحاذاة
  الصندوق الدوري الأصلي أو عدّادات العبور.

**التحقق** · يستخدم [الاختبار](../tests/test_alignment.py) دورانًا بمقدار 90° حول محور z
وإزاحة `(1.2, 0.5, 0.2)` نانومتر. حدّ الخطأ لكل مركّبة هو 10⁻¹² نانومتر
مقارنة بالمرجع و10⁻⁶ نانومتر مقارنة بمحاذاة MDTraj.
المحاذاة المرجّحة بالكتلة ما زالت مخطّطة.

## متاح الآن · حساب RMSD للعمود الفقري البروتيني

شغّل `backbone_rmsd()` من جذر المستودع بعد تثبيت إضافة MDAnalysis.
يتضمن المثال الاصطناعي ALA–GLY–ALA اثنتي عشرة ذرة وخريطة موثوقة لملف DCD
وعدّادات عبور. استخدم `unwrap()` أولًا عند وجود العدّادات. في غيابها تأكّد
بنفسك من استمرارية الإحداثيات عبر الحدود.

```python
from pathlib import Path
from kidepolku import Trajectory


def backbone_rmsd(folder="tests/fixtures/trajectory"):
    root = Path(folder)
    trace = Trajectory.open(root / "backbone.pdb", root / "backbone.dcd").unwrap()
    backbone = (
        trace.select(atom_name="N")
        .or_(trace.select(atom_name="CA"))
        .or_(trace.select(atom_name="C"))
        .or_(trace.select(atom_name="O"))
    )
    result = trace.rmsd(backbone, reference=0, align=True)
    for time, value in zip(result.times, result.values):
        print(time, value)
    if result.summary is not None:
        print(result.summary)
    else:
        print(result.warnings)
    return result
```

- اختر `align=True` لمحاذاة الذرات المختارة على الإطار صفر بطريقة Kabsch
  بالدوران والإزاحة دون انعكاس، ثم قياس الذرات نفسها. يمكنك تغيير `reference`
  باختيار فهرس يبدأ من الصفر. يقيس `align=False` الإحداثيات الحالية مباشرة
  ويحافظ على أي محاذاة سابقة. يبقى المسار الأصلي دون تغيير. نحسب الجذر
  التربيعي لمجموع مربعات المسافات مقسومًا على عدد الذرات، بأوزان متساوية.
- أعطى الإطاران المتطابقان صفرًا بالضبط. عند 0.02 بيكوثانية أعطت الحركة
  الصلبة 0.825631 نانومتر قبل المحاذاة وأقل من 10⁻¹² بعدها. عند 0.03 بيكوثانية
  أعطت إزاحة ذرة أكسجين واحدة بمقدار 0.5 نانومتر نتيجة 0.144338 قبل المحاذاة
  و0.129560 بعدها. بقي للانعكاس فرق 0.050992 نانومتر بعد المحاذاة.
- خمسة إطارات تعطي تحذيرًا بقصر السلسلة و`summary=None`. النافذة الثابتة تمنع
  التقدير أيضًا. بدءًا من 100 إطار منتظم يطبّق `result.summary` فحص الارتباط
  السابق على كل القيم بما فيها الإطار المرجعي. تحقّق من `summary.uncertainty`
  قبل عرض المتوسط مع خطئه، فقد تحجبه التحذيرات. ثبات RMSD لا يثبت الاتزان.
  يسجّل `result.provenance` الهويات والمرجع وقرار المحاذاة والتحويلات السابقة
  وبصمات الملفات ونافذة التشخيص.

## يعمل اليوم · مقارنة الأرجون بثلاثة محركات

ثبّت المحركات الثلاثة محليًا وشغّل `compare_argon()` بعد التعريف. نستخدم السرعات نفسها وخطوة زمنية واحدة ونموذجًا محايدًا بلا منظم حرارة أو ضغط. الحرارة 85 كلفن عند البداية فقط. راجع [الملفات والحدود](GROMACS.md).

```python
from kidepolku import GROMACS, NVE


def compare_argon():
    common = Simulation(
        system=system,
        ensemble=NVE(initial_temperature=85 * K, shared_velocities=True),
        timestep=1 * fs,
        seed=42,
        potential=potential,
    )
    for engine in (
        LAMMPS(thermo_every=1, dump_every=1, block_size=10),
        OpenMM(),
        GROMACS(),
    ):
        print(common.check(engine))
        result = common.run(steps=100, backend=engine)
        print(result.temperature, result.pressure, result.total_energy, result.directory)
```

## يعمل اليوم · تصحيح فاينمان–هيبس للأرجون عبر LAMMPS

استخدم نظام الأرجون المكوّن من 216 ذرة من الخطوة الثانية. بعد تثبيت `lmp` نفّذ المثال ثم استدعِ `print(fh_argon())` لعرض مسار الجدول. تغيير مسافة القطع يوضّح كيف تنشئ نسخة معدّلة. التشغيل يستخدم القيم الأصلية. يجب أن تطابق حرارة التصحيح الثابتة، 85 كلفن، الحرارة المطلوبة في NVT.

```python
from kidepolku import FeynmanHibbsLennardJones


def fh_argon():
    potential = FeynmanHibbsLennardJones.for_substance("argon", temperature=85 * K, order=2)
    print(potential.parameters)
    print(potential.source)
    print(potential.with_parameters(cutoff=0.9 * nm).overrides)
    study = Simulation(system, NVT(85 * K), 2 * fs, 42, potential)
    engine = LAMMPS()
    checks = study.check(engine)
    if checks.status != "ok":
        raise ValueError(str(checks))
    run = study.run(steps=20_000, backend=engine)
    print(run.temperature, run.pressure, run.potential_energy)
    return run.directory / "fh2.table"
```

تعني `order=2` إدراج الحد المتناسب مع ℏ². راجع [المعادلة والحدود](FEYNMAN_HIBBS.md). الطاقة تخص النموذج الفعّال، ولا يمكن اعتبارها قياسًا مباشرًا للطاقة الداخلية الكمومية.

**غير متاح حاليًا** · يرفض البرنامج الرتب الأعلى وتشغيل FH2 عبر OpenMM أو GROMACS.

## متاح الآن · زوج نيون M1 في LAMMPS

بعد تثبيت الحزمة وتوفير الأمر `lmp` شغّل التعريف التالي ثم
`print(neon_pair())`. يطبع مسار الملفات. لفحص الجدول والمدخلات دون تشغيل
المحرك استبدل سطر التشغيل وما بعده داخل الدالة بالسطر
`return engine.prepare(study, steps=10).directory`.

```python
from kidepolku import (
    K,
    LAMMPS,
    NVT,
    Atom,
    Box,
    NeonHellmann2021,
    Simulation,
    System,
    Thermostat,
    angstrom,
    e,
    fs,
    nm,
)


def neon_pair():
    potential = NeonHellmann2021.feynman_hibbs(temperature=30.26 * K)
    print(potential.parameters)
    print(potential.source)
    print(potential.pair_energy(3.2 * angstrom))
    print(potential.pair_force(3.2 * angstrom))
    atoms = [
        Atom("Ne", (x * angstrom, 1 * nm, 1 * nm), charge=0 * e, mass=potential.mass)
        for x in (0, 3.2)
    ]
    system = System.from_atoms(atoms, Box.cubic(4 * nm))
    bath = NVT(potential.temperature, Thermostat(100 * fs))
    study = Simulation(system, bath, 0.5 * fs, 42, potential)
    engine = LAMMPS(forces=True, thermo_every=1, dump_every=1)
    print(study.check(engine))
    run = study.run(steps=10, backend=engine)
    print(run.thermo[0].potential_energy, run.trajectory[0].forces)
    return run.directory
```

نستخدم جدول M1 المرفق عند 30.26 كلفن فقط. توجد قفزة في الطاقة قرب
1.2 أنغستروم. يوقف المحرك التجربة إذا انخفضت المسافة عن 1.21 أنغستروم.
راجع تحذيرات الجدول في `screen.txt` و[حدود التحقق](NEON_M1.md).
عشر خطوات لذرتين لا تكفي لتقدير عدم اليقين أو استنتاج خصائص السائل.

## متاح الآن · نموذج M3 مع إضافة Ne₃ الخارجية

تحتاج إلى نسخة متوافقة من `lmp` وإلى [مجلد الإضافة الأصلي](NEON_M3.md).
بعد تعريف الدالة، نفّذ `print(neon_trimer("plugin"))` من المجلد الذي يحتوي
على مجلد `plugin`. يستخدم المثال مواضع الذرات الثلاث من اختبار الحزمة.
لتجربة M1 وحده، غيّر `three_body=True` إلى `False` واطبع
`row.potential_energy` بدل طاقات المكوّنات.

```python
from kidepolku import (
    K,
    LAMMPS,
    NVT,
    Atom,
    Box,
    NeonHellmann2021,
    Simulation,
    System,
    Thermostat,
    angstrom,
    e,
    fs,
    nm,
)


def neon_trimer(plugin_dir):
    potential = NeonHellmann2021.feynman_hibbs(temperature=30.26 * K, three_body=True)
    print(potential.parameters)
    print(potential.source)
    xy = [(0, 0), (3, 0), (0.875, 3.3888604279314896)]
    atoms = [
        Atom("Ne", (x * angstrom, y * angstrom, 0 * angstrom), 0 * e, potential.mass)
        for x, y in xy
    ]
    system = System.from_atoms(atoms, Box.cubic(5 * nm))
    bath = NVT(potential.temperature, Thermostat(100 * fs))
    study = Simulation(system, bath, 0.5 * fs, 42, potential)
    engine = LAMMPS(neon_plugin=plugin_dir, forces=True, thermo_every=1, dump_every=1)
    print(study.check(engine))
    run = study.run(steps=10, backend=engine)
    row = run.thermo[0]
    print(row.pair_energy, row.damped_atm_energy, row.short_range_energy)
    return run.directory
```

يخصّ تصحيح FH2 التفاعل الثنائي فقط. استخدم NVT عند 30.26 كلفن
وأطوال صندوق أكبر من 40 أنغستروم. يتوقف التشغيل إذا نزلت المسافة بين
ذرتين عن 1.21 أنغستروم. عشر خطوات لا تكفي لتقدير عدم اليقين.
يرفض OpenMM وGROMACS نموذج M3.

## متاح الآن · موتر إجهاد النيون في LAMMPS

نفّذ `run = neon_stress()` لاختبار M1. لاختبار M3 استخدم الإضافة
الأصلية ونفّذ `run = neon_stress(three_body=True, plugin_dir="plugin")`.
تبدأ العينات عند الخطوة صفر. تعني `every=5` خمس خطوات، مدة كل منها
0.5 فيمتوثانية، أي عينة لحظية كل 2.5 فيمتوثانية.

```python
from kidepolku import (
    K,
    LAMMPS,
    NVT,
    Atom,
    Box,
    NeonHellmann2021,
    Simulation,
    System,
    Thermostat,
    angstrom,
    e,
    fs,
    nm,
)


def neon_stress(*, three_body=False, plugin_dir=None):
    potential = NeonHellmann2021.feynman_hibbs(temperature=30.26 * K, three_body=three_body)
    h = 3.3888604279314896
    xyz = [(20, 20, 20), (23, 20, 20), (20.875, 20 + 0.8 * h, 20 + 0.6 * h)]
    atoms = [
        Atom("Ne", (x * angstrom, y * angstrom, z * angstrom), 0 * e, potential.mass)
        for x, y, z in xyz
    ]
    system = System.from_atoms(atoms, Box.cubic(5 * nm))
    bath = NVT(potential.temperature, Thermostat(100 * fs))
    simulation = Simulation(system, bath, 0.5 * fs, 42, potential)
    study = simulation.sample_stress(every=5)
    engine = LAMMPS(neon_plugin=plugin_dir, dump_every=5, velocities=True, forces=True)
    run = study.run(steps=20, backend=engine)
    for row in run.stress:
        print(row.time, row.pressure, row.total.xy, row.kinetic.xy, row.pair.xy)
        if row.three_body is not None:
            print(row.three_body.xy, row.damped_atm.xy, row.short_range.xy)
    print(run.directory)
    return run
```

يعرض `run.stress[0].total.matrix` موتر الضغط المتماثل 3 × 3 بوحدة
الميغاباسكال. الانضغاط موجب. اعكس إشارة كل مركبة إذا أردت إجهاد كوشي
الذي يعدّ الشد موجبًا. يحفظ الملف `stress.dat` القيم الخام بوحدة
الضغط الجوي. راجع `in.lammps` و`provenance.json` في المجلد نفسه.
يبقى حد الأمان 1.21 أنغستروم فعّالًا. يرفض OpenMM وGROMACS هذا الطلب.

تختبر تجربة NVT القصيرة [اتساق الموتر](NEON_STRESS.md). استخدمنا
فاصل العينات الخاص بمسار NVE في المقال. أمّا قياس ضغط NVT في المقال
فكان كل 50 فيمتوثانية. هذه العيّنات لا تكفي لتقدير ضغط السائل أو عدم
اليقين. لقياس الضغط راجع التجربة المنفصلة أدناه.

## تجربة مستقلة مصغّرة لضغط النيون

بعد تثبيت LAMMPS محليًا، شغّل `p10_pressure()`. تنشئ الدالة حالة ابتدائية
غير منتظمة بكثافة P10 وتنفّذ مسار NVT متصلًا عند 30.26 كلفن.
تأخذ عينة كل 50 فيمتوثانية. يستغرق مثال M1 عدة دقائق على نواة واحدة.

```python
from kidepolku import LAMMPS, NeonLiquid, g_per_cm3, ps


def p10_pressure():
    liquid = NeonLiquid(density=1.20894944082 * g_per_cm3, atoms=1100, seed=940038)
    result = liquid.measure_pressure(
        backend=LAMMPS(), equilibration=1 * ps, window=2.5 * ps, block_samples=10
    )
    print(result.density, result.temperature, result.minimum_distance)
    print(result.pressure, result.standard_error)
    return result.run.directory
```

يعرض `pressure.json` المتوسط مع طرفي النافذة، أي 51 عينة، وتقديرًا
أوليًا للخطأ المعياري من خمس كتل. يسجّل `minimum.dat` أقصر مسافة في كل
خطوة، وتبقى الحماية عند 1.21 أنغستروم فعّالة. لا تثبت التجربة القصيرة
بلوغ الاتزان أو إعادة إنتاج نتائج المقال.

يحتاج M3 إلى صندوق أكبر. مثلًا، أنشئ الحالة باستخدام
`NeonLiquid(1.20894944082 * g_per_cm3, atoms=4000, seed=941038, three_body=True)`
ومرّر `LAMMPS(neon_plugin="plugin")` إلى `measure_pressure`.
المدة الافتراضية 100 بيكوثانية، وهي مكلفة. راجع
[تقدير الزمن وتعليمات Slurm](NEON_PRESSURE.md) قبل التشغيل.
لا يدعم OpenMM وGROMACS هذا البروتوكول.

## V09b · قراءة مستقلة للرسم الجزيئي

تتطلب المقارنة إضافة mdanalysis. تقارن المعرّفات وترتيبها والكتل والشحنات والاتصالات مع ملف PSF الاصطناعي. لا يفحص هذا الملف معاملات الطاقة.

```pycon
>>> from kidepolku import Topology
>>> t = Topology.read("tests/fixtures/topology/linear4.json")
>>> t.check_graph("tests/fixtures/topology/linear4.psf")["ids"]
(31, 7, 92, 14)
```

## V10 · فحص حدّ واحد

استخدم المعرّفات بترتيب الملف وزوايا بالراديان. النتيجة طاقة ومشتقة بالنسبة للمسافة أو الزاوية. المقارنة مع OpenMM اختبار فقط.

```pycon
>>> from kidepolku import Topology, nm, rad
>>> t = Topology.read("tests/fixtures/topology/linear4.json")
>>> t.audit_term((31, 7), at=0.20 * nm).energy
1.5 kJ/mol
>>> t.audit_term(t.chain, at=1.5 * rad).gradient
```

## V11 · فحص استثناءات الأزواج

يحدّد الملف الاصطناعي خمسة أزواج مستبعدة وزوجًا بمعاملين منفصلين. تُحسب سيغما بالمتوسط الحسابي وإبسيلون بالمتوسط الهندسي قبل التحجيم. لا تصلح القيم لمادة حقيقية.

```pycon
>>> from kidepolku import Topology
>>> t = Topology.read("tests/fixtures/topology/linear4.json")
>>> p = t.audit_pairs("tests/fixtures/topology/pairs.json").one_four
>>> p.lj_scale, p.electrostatic_scale
(0.5, 0.8)
```

## V12 · فحص سياسة القطع

الإزاحة ثابتة لطاقة زوج الأرجون داخل مسافة القطع. تتغير القوة فجأة إلى الصفر عند القطع. لا يدعم الفحص التبديل أو تصحيح الذيل.

```pycon
>>> from kidepolku import LennardJones
>>> audit = LennardJones.for_substance("argon").audit_cutoff(tail=False)
>>> audit.energy_offset, audit.inside_force
```

## V13 · قراءة توقف تصغير الطاقة

يعرض تشغيل البروتين جذر متوسط مربعات مركّبات القوى بوحدة kJ/mol/nm وعدد التكرارات لكل جولة. مع القيود قد يختلف تدرّج دالة التصغير عن القوى الفيزيائية ولا تؤكد النتيجة التقارب. في اختبار بلا قيود كانت القيمة 26.92515 بعد خطوة و0.00001027 بعد سبع مقابل حد 0.0001.

```pycon
>>> run.minimization.status
>>> run.minimization.force_rms
>>> run.minimization.passes
```

## V14a · مراجعة ضبط حرارة الأرجون

ابدأ بدالة argon من examples/compare_engines.py ذات 216 ذرة. يفحص الأمر إعدادات GROMACS قبل التكامل لمجموعة System واحدة عند 85 كلفن بزمن اقتران 0.1 بيكوثانية كل خطوة وبذرة 42 وحجم ثابت. يتحقق من 645 درجة حرية ويرفض تبديل الخوارزمية.

```pycon
>>> from dataclasses import replace
>>> from kidepolku import GROMACS, NVT, Thermostat, K, fs
>>> bath = replace(argon(), ensemble=NVT(85 * K, Thermostat(100 * fs)))
>>> folder = GROMACS().prepare_v_rescale(bath, 20, group="System")
```

## V14b · تشغيل NVT بعد التحقق

استخدم bath من V14a. حفظنا 21 قراءة ومسار run.trr. تغيّرت الحرارة من 84.99998 إلى 83.10931 كلفن خلال 20 فيمتوثانية في GROMACS 2025.2. اتفقت النتائج ضمن 0.0001 بوحدات المحرك مع إعداد مستقل يستخدم ملف البداية نفسه. المدة غير كافية لإثبات توزيع الحرارة أو تقدير عدم اليقين.

```pycon
>>> run = GROMACS().run_v_rescale(bath, 20, group="System")
>>> run.directory / "thermo.csv"
```

## ضبط حرارة الأرجون باستخدام OpenMM

بعد تثبيت إضافة OpenMM شغّل `python examples/openmm_argon_nvt.py` من مجلد المشروع
أو استخدم المثال التالي. يبدأ الصندوق بـ216 ذرة أرجون متعادلة عند 85 كلفن.
الخطوة 2 فيمتوثانية وزمن الاقتران 100 فيمتوثانية، أي أن معامل الاحتكاك 10 لكل
بيكوثانية. يبقى `OpenMM()` العادي لمسار NVE عند استخدام هذا النموذج.

```pycon
>>> from examples.openmm_argon_nvt import argon_bath
>>> from kidepolku import OpenMM, ps
>>> study = argon_bath()
>>> backend = OpenMM.langevin_middle(every=25)
>>> print(study.check(backend))
>>> run = study.run(duration=64 * ps, backend=backend)
>>> review = run.diagnose("temperature", discard=161)
>>> print(review.mean, review.uncertainty, review.warnings)
```

نسجّل كل 25 خطوة، أي كل 50 فيمتوثانية. نستبعد صراحةً أول 161 قراءة من الصفر
حتى 8 بيكوثوانٍ. يحفظ [المسار](OPENMM_HANDOFF.md#argon-at-fixed-temperature)
المواضع عند وقت التسجيل. تُحسب الحرارة من سرعات نصف الخطوة بعد طرح حركة مركز
الكتلة للقياس فقط. يجمع الضغط ومجموع الطاقة بين قيم من زمنين متقاربين.
ظهر تحذير انجراف للبذرة 42 في أول 32 بيكوثانية. عند تمديد المسار إلى 64
بيكوثانية أعطى الفحص ‎85.064 ± 0.177‎ كلفن على OpenMM 8.6.1 باستخدام المعالج.
أعطت [خمس بدايات جديدة](../developer/benchmarks/M27.md#openmm-langevin-middle-extension)
‎85.108 ± 0.083‎ كلفن، والخطأ المعياري هنا بين التكرارات. لا يثبت الفحص الاتزان.

## V15a · فحص مقترح ضبط الضغط

نستخدم صندوق الأرجون نفسه مع تحكم حراري وضغط مستهدف 1 بار. نختار C-rescale لجميع المحاور كل خمس خطوات وزمن اقتران 2 بيكوثانية. الانضغاطية 0.0001 لكل بار قيمة اختبار بلا ادعاء أنها خاصية مقاسة للأرجون. الأمر يفحص إعدادات المحرك فقط.

```pycon
>>> from kidepolku import NPT, Barostat, IsotropicCRescale, ps, bar
>>> cell = replace(bath, ensemble=NPT(85 * K, 1 * bar, Thermostat(100 * fs), Barostat(2 * ps)))
>>> coupling = IsotropicCRescale(compressibility=0.0001 / bar, every=5)
>>> folder = GROMACS().prepare_v_rescale(cell, 20, group="System", pressure=coupling)
```

## V15b · قراءة مسار الضغط القصير

في مثال V15a تغيّر الحجم من 10.6480 إلى 10.6743 نانومتر مكعّب. أعدنا حساب الكثافة من أبعاد TRR وكتل 216 ذرة فكان الفرق أقل من 0.001 كغ/م³ في القراءات الـ21. يُرفض ثبات الحجم في هذا الفحص. لم نثبت الاتزان أو تكافؤ التحكم بالضغط مع طريقة مونت كارلو للبروتين.

```pycon
>>> run = GROMACS().run_v_rescale(cell, 20, group="System", pressure=coupling)
>>> run.cells[-1].volume, run.cells[-1].density
```

## V16a · استئناف تجربة NVE محددة

استعمل argon من examples/compare_engines.py مع 216 ذرة وبذرة 42 وحرارة أولية 85 كلفن وخطوة 1 فيمتوثانية. نحفظ بعد الخطوة 20 من 40 ونحتفظ بالكائن وبصمة السجل. يتحقق البرنامج من نسخة المحرك ذات الدقة المختلطة وملفاته ثم يستأنف على نسخ في مجلد جديد. لا يدعم الانتقال بين الإصدارات.

```pycon
>>> saved = GROMACS().pause_nve(argon(), 40, after=20)
>>> continued = saved.resume(argon(), backend=GROMACS())
```

## V16b · التحقق من نقطة الوصل

نقارن تشغيل V16a بتشغيل متصل. يجب ظهور كل خطوة من 0 إلى 40 مرة واحدة. كانت أكبر الفروق صفرًا للقراءات الخمس على هذا المعالج. نرفض تكرار الخطوة 20 حتى بعد تحديث البصمة. حدود الدقة في GROMACS.md تخص هذا الاختبار.

```pycon
>>> whole = argon().run(40, backend=GROMACS())
>>> comparison = saved.check_continuity(continuous=whole, continued=continued)
>>> comparison.total_energy
```

## V17 · فحص تقييد الموضع الدوري

تحسب OpenMM الطاقة والقوة عند موضع واحد وتحفظ ملفات XML. الإزاحة لأقرب صورة تساوي ‎−0.2 نانومتر، والطاقة 2 كيلوجول/مول والقوة ‎+20 كيلوجول/مول/نانومتر. المرجع ثابت. تُرفض حالة نصف الصندوق. لا يتضمن الفحص تكاملًا زمنيًا.

```pycon
>>> from kidepolku import OpenMM, Atom, Box, nm, g_per_mol, kJ_per_mol
>>> site = Atom("Ar", (1.9 * nm, 0.2 * nm, 0.3 * nm), mass=39.948 * g_per_mol)
>>> spring = 100 * kJ_per_mol / nm**2
>>> reading = OpenMM().restrain_position(
...     site, reference=(0.1 * nm, 0.2 * nm, 0.3 * nm), spring=spring, box=Box.cubic(2 * nm)
... )
>>> reading.energy, reading.forces
```

## V18 · فحص تقييد المسافة

في GROMACS وضعنا ذرتي أرجون على محور واحد في صندوق ضلعه 2 نانومتر وعطّلنا التفاعلات الأخرى. عند مسافة 0.5 نانومتر وهدف 0.3 كانت القوتان ‎+20 و‎−20 كيلوجول/مول/نانومتر. بقي عند الهدف أثر عددي يقارب 5.4e-7. لا يشمل الفحص مجموعات متعددة الذرات أو حساب الطاقة الحرة.

```pycon
>>> from kidepolku import GROMACS, nm, kJ_per_mol
>>> pull = GROMACS().restrain_distance(
...     separation=0.5 * nm, target=0.3 * nm, spring=100 * kJ_per_mol / nm**2
... )
>>> pull.energy, pull.forces_x
```

## V19 · قراءة قوى زوج الذرات

نستخدم نظام أرجون بذرتين وسرعات ابتدائية مشتركة. نراجع هوية كل ذرة من GRO وموضعها في TRR عند الخطوة صفر. الطاقة تخص الصندوق كله. عند مسافة 0.4 نانومتر كانت القوة على الذرة الثانية ‎−5.434869 كيلوجول/مول/نانومتر. لا يشمل ذلك ملفات TRR عشوائية.

```pycon
>>> from kidepolku import (
...     GROMACS,
...     Atom,
...     Box,
...     NVE,
...     K,
...     e,
...     fs,
...     g_per_mol,
...     nm,
...     System,
...     Simulation,
...     LennardJones,
... )
>>> sites = [
...     Atom("Ar", (x * nm, 1 * nm, 1 * nm), 0 * e, 39.948 * g_per_mol) for x in (0.25, 0.65)
... ]
>>> pair = Simulation(
...     System.from_atoms(sites, Box.cubic(2 * nm)),
...     NVE(initial_temperature=85 * K, shared_velocities=True),
...     1 * fs,
...     42,
...     LennardJones.for_substance("argon"),
... )
>>> GROMACS().energy_forces(pair).forces
```

## V20 · قياس التذبذب بعد المحاذاة

نختار الإطارات الأربعة الأولى من المثال ونحاذي الذرات 0 إلى 10 ونقيس الأكسجين الأخير. إزاحة واحدة قدرها 0.5 نانومتر تعطي تذبذبًا 0.21650635 نانومتر حول المتوسط. بإعادة حساب المتوسط داخل كل كتلة نحصل على صفر و0.25 نانومتر. لا نفترض استقلال الكتلتين. يلزم التأكد من اتصال الجزيء.

```pycon
>>> from dataclasses import replace
>>> from kidepolku import Trajectory
>>> trace = Trajectory.open("backbone.pdb", "backbone.dcd").unwrap()
>>> four = replace(trace, frames=trace.frames[:4])
>>> oxygen = four.select(indices=[11])
>>> profile = four.rmsf(oxygen, fit=oxygen.not_(), block_size=2)
>>> profile.values
```

## V21 · قياس نصف قطر القصور الكتلي

تأكد من اتصال الذرات قبل حساب نصف القطر حول مركز الكتلة في كل إطار من مثال V20. مفاتيح الكتل أرقام PDB الأصلية، أما فهرس الاختيار فيبدأ من صفر. الكتلتان الافتراضيتان 14 و12 غ/مول تعطيان 0.07050116 نانومتر. لا تكفي خمسة إطارات لتقدير عدم اليقين.

```pycon
>>> from kidepolku import g_per_mol
>>> size = trace.gyration(
...     trace.select(indices=[1, 0]), masses={1: 14 * g_per_mol, 2: 12 * g_per_mol}, whole=True
... )
>>> size.mean, size.warnings
```

## V22 · حساب التلامس الدوري

في ملفات العبور نحسب كل زوج مختلف مرة واحدة لكل إطار، باختيار أقرب صورة ومسافة أقل تمامًا من 1.3 نانومتر. هذا حد هندسي. يمكن استبعاد الذرات في السلسلة والبقية نفسيهما. النسب للأزواج (0،1) و(0،2) و(1،2) هي 0.4 وصفر و0.6 في خمسة إطارات دون افتراض استقلال العينات.

```pycon
>>> from kidepolku import Trajectory, nm
>>> path = Trajectory.open("sites.pdb", "crossing.dcd")
>>> sites = path.select(indices=[0, 1, 2])
>>> report = path.contacts(sites, sites, 1.3 * nm, exclude_same_residue=True)
>>> report.pairs, report.occupancy
```

## V23 · فحص رابطة هيدروجينية معيّنة

في ملفات events الاصطناعية نختار أرقام PDB ونفحص اتصال المانح بالهيدروجين. نختار أقرب صورتين للمانح ونشترط أن تقل مسافة المانح والمستقبِل عن 0.35 نانومتر وأن تزيد الزاوية عند الهيدروجين عن 150 درجة. نجح إطار واحد من ثلاثة. لا نستنتج الأدوار الكيميائية أو عمر الرابطة.

```pycon
>>> from kidepolku import Trajectory, Topology, nm
>>> geometry = Trajectory.open("events.pdb", "events.dcd")
>>> events = geometry.hbonds(
...     Topology.read("events.json"),
...     donor=7,
...     hydrogen=31,
...     acceptor=14,
...     max_distance=0.35 * nm,
...     min_angle_degrees=150,
... )
>>> events.events, events.occupancy
```

## V24 · عدّ القشور الشعاعية لنوع واحد

في مثال V23 سجّلنا زوج أكسجين واحدًا في كل قشرة عبر الإطارات. تُضمّ الحافة الدنيا وتُستبعد العليا ولا يتجاوز نصف القطر نصف أقصر ضلع. نطبّع بمجموع N(N−1) مضروبًا في حجم القشرة ومقسومًا على ضعف حجم كل صندوق. نستبعد الذات فقط. عدد الجيران التراكمي يصل إلى 1. هذا فحص هندسي صغير.

```pycon
>>> rdf = geometry.rdf(geometry.select(element="O"), edges=[x * nm for x in (0, 0.3, 0.4, 0.6)])
>>> rdf.counts, rdf.values, rdf.coordination
```

## V25 · فحص نافذة الانتشار

استخدم مسارات مستقلة مفكوكة الالتفاف ثلاثية الأبعاد بلا محاذاة مع صندوق ثابت وتوقيت موحد. نحتفظ بالانجراف ويجب تبرير إهمال أثره واختيار التأخيرات حتى ربع طول المسار. الميل اللوغاريتمي بين 0.8 و1.2 فحص أولي. نقسم ميل كل مسار على ستة ونحسب فاصل ستودنت بين المسارات. أعطى الاختبار 0.005171 ± 0.000127 نانومتر²/بيكوثانية مقابل 0.005. يجب التحقق من الاستقلال.

```pycon
>>> from kidepolku import diffusion
>>> # walks maps independent seeds to unwrapped trajectories, as in tests/test_diffusion.py
>>> result = diffusion(
...     walks,
...     walks[100].select(indices=[0]),
...     fit_lags=(1, 16),
...     drift="retain",
...     justification="Mean-zero random walks, fixed short lags",
... )
>>> result.mean, result.interval95
```

## V26 · مراجعة هوية ملف SDF

ثبّت الإضافة الاختيارية rdkit. المثال الأصلي للكحول المتعادل C4H10O يحتوي على 15 ذرة مرقّمة و14 رابطة وتشكيل S عند الذرة 2. يرفض القارئ الغموض والمتماكب الآخر وغياب الترقيم والتكافؤ غير السليم. لا نستنتج شحنات جزئية أو معاملات من الاسم.

```pycon
>>> from kidepolku.bio import Ligand
>>> ligand = Ligand.review_sdf("tests/fixtures/ligand/butanol.sdf")
>>> ligand.formula, ligand.charge, ligand.stereo
```

## V27 · توليد شكل ابتدائي واحد

نستخدم بنية V26. يحفظ ملف conformer.sdf الإحداثيات بالأنغستروم ويعرض البرنامج القيم بالنانومتر. بالبذرة 42 كان الموضع الأول ‎(−0.11463, −0.10973, −0.00759) نانومتر. نفحص التشكيل S من المواضع ونتوقف إن فشل التوليد. لا نستنتج وضع ارتباط أو توزيعًا.

```pycon
>>> shape = ligand.conformer(seed=42)
>>> shape.positions[0], shape.sdf_sha256
```

## V28 · تعيين شحنات الرسم الكيميائي

نختار Gasteiger صراحةً في RDKit بإصدار 2025.9.6 و12 تكرارًا دون استخدام شكل ثلاثي الأبعاد. شحنة الأكسجين ‎−0.39343009 e. مجموع الشحنات يختلف عن الصفر بأقل من 1e-10 e قبل أي تعديل. يربط charges.csv الشحنات بأرقام الذرات. لا يثبت هذا دقة نموذج القوى.

```pycon
>>> charges = ligand.charges(method="Gasteiger")
>>> charges.total, charges.csv_sha256
```

## V29a · فحص سجل معاملات OpenFF

بإضافة openff نفحص ledger.json. استخدمنا معاملات Sage 2.2.1 دون قيود مع شحنات Gasteiger المحددة صراحة من V28. تحققنا من 15 موقعًا و14 رابطة و25 زاوية و30 مسار التواء ومعاملات 105 أزواج. هذا نموذج اختبار مختلط ولا يثبت دقة مجال القوى.

```pycon
>>> model = charges.parameterize(force_field="openff_unconstrained-2.2.1.offxml")
>>> model.counts, model.ledger_sha256
```

## V29b · فحص جزيء منفرد

نجمع إحداثيات V27 مع معاملات V29a. الطاقة 71.54309909 كيلوجول/مول بالبذرة 42. اتفقت مركّبات القوى الـ45 مع مشتقات مستقلة ضمن 0.0001 كيلوجول/مول/نانومتر. يمكن مراجعة system.xml وstate.xml. لا توجد محاكاة بروتين أو استنتاج ارتباط.

```pycon
>>> from kidepolku import OpenMM
>>> point = OpenMM().isolated_ligand(model, shape)
>>> point.energy, point.forces[0]
```

## V30 · ربط التقدير المسجّل بمصدره

لتشغيل LAMMPS مكتمل بنظام NVT له تقدير عدم يقين للضغط نسجّل النتيجة الأصلية. مصدر الضغط هو log.lammps. يحفظ ملف جديد روابط المسار والتصدير الأول وطريقة التقدير والمرحلة والادعاء. تُرفض نتيجة منسوخة أو من تشغيل آخر أو اسم ملف مستخدم. لا تثبت البصمة هوية المؤلف.

```pycon
>>> from kidepolku import Experiment
>>> study = Experiment("Pressure?", "Finite pressure.", simulation, run=run)
>>> study.add_result(run.pressure)
>>> study.add_claim("Pressure was recorded.", [run.pressure])
>>> study.export_evidence(run.pressure, "pressure-evidence.json", stage="NVT")
```

## V31 · مراجعة تشغيلات الأرجون دون اتصال

استخدم محاكاة ومجلدات examples/compare_engines.py. نتحقق من مدخلات NVE المشتركة و100 خطوة وتوافق أخذ العينات. احفظ البصمة منفصلة ثم استعمل ArgonManifest(path, digest) لاحقًا. يجب نجاح المحركات الثلاثة لقبول المقارنة. يحتوي السجل على الإحداثيات والإعدادات دون المسارات المحلية. سلامة الملفات لا تثبت التكافؤ الفيزيائي.

```pycon
>>> from pathlib import Path
>>> from kidepolku import ArgonManifest
>>> folders = {name: Path(name) for name in ("LAMMPS", "OpenMM", "GROMACS")}
>>> pin = ArgonManifest.create(simulation, "inventory.json", directories=folders)
>>> pin.sha256, pin.recheck(folders)
```

## V32 · مراجعة نطاق النسخة المرشحة

يسجل candidate.json حالة البنود الثمانين وحدود المسارات وإصداراتها وبصمات اختباراتها. تعني local-test اختبارًا محليًا محددًا ولا تفحص جهازك. يطبع Slurm قالبًا فقط ويبقى MPI تجريبيًا حتى التحقق الفعلي من المجدول والإضافة. لا يوجد أمر إرسال هنا.

```pycon
>>> from kidepolku import capability
>>> capability("preflight").limit
>>> capability("mpi").status
>>> capability("argon").evidence
```

## V33 · اقرأ تقرير التحقق المحلي

يعرض [تقرير V32](CANDIDATE_VERIFICATION.md) حدود 14 مسارًا. نجح 741 اختبارًا في البيئة الكاملة وفي عشر بيئات منفصلة بعد حساب الاختبارات المكررة مرة واحدة. لا تثبت هذه النتائج نجاح التشغيل على الحاسوب الفائق أو سهولة الاستخدام لباحث مستقل.

```pycon
>>> from kidepolku import capability
>>> capability("ligand").providers
>>> capability("ligand").manifest_sha256
```

## V34 · اقرأ قرار الإصدار

[إصدار 1.0 مؤجل](RELEASE_DECISION.md). لم تُسجّل أي تجربة مستقلة لباحث حتى الآن. اقرأ حدود كل مسار قبل استخدامه. نتائج الاختبارات المحلية لا تثبت سهولة الاستخدام أو الجاهزية للتشغيل على الحاسوب الفائق.

```pycon
>>> from kidepolku import capability
>>> capability("argon").limit
>>> capability("mpi").status
```
