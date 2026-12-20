# اختبار ضغط النيون على Roihu قبل الحملة

**نفّذ الأوامر بنفسك في جلستك على Roihu.** لا حاجة لإرسال كلمة مرور أو مفتاح
SSH أو رمز GitHub. هذا الاختبار يستهلك من رصيد المشروع. لن يرسل أي مهمة
أخرى تلقائيًا. لا تشغّل ملف الحملة `neon_pressure.sbatch` في هذه المرحلة.

## ١. نقل الملفات

1. من صفحة المستودع الخاص على GitHub اختر الفرع `main` ثم **Code** ثم
   **Download ZIP**. احتفظ باسم `Kidepolku-main.zip`.
2. احصل على `neon3b-plugin.zip` الأصلي من ملفاتك الخاصة بحزمة
   [Zenodo](https://doi.org/10.5281/zenodo.22110423). الإضافة خارج المستودع.
   إذا كان لديك مجلد `plugin` مفكوكًا، يمكنك نقله كاملًا مع المشروع عبر
   لوحة SFTP في MobaXterm بدلًا من رفع الأرشيف.
3. افتح [واجهة Roihu](https://www.roihu.csc.fi/) ثم **Files** واختر مجلد
   المنزل. ارفع الملفين عبر **Upload**. لا تستبدل ملفًا سابقًا بالاسم
   نفسه. اترك الصفحة مفتوحة حتى ينتهي النقل.
4. افتح الطرفية على Roihu وتحقق من حساب المشروع المتاح لك بالأمر
   `csc-workspaces`. استبدل `project_XXXXXXX` بالاسم الكامل للحساب.
   استخدم الجلسة نفسها لبقية الخطوات.

```bash
export CSC_PROJECT=project_XXXXXXX
export BENCH_DIR="$(mktemp -d "/scratch/$CSC_PROJECT/neon-p10.XXXXXX")"
echo "$BENCH_DIR"
```

احتفظ بالمسار المطبوع. إذا لم يظهر مسار صحيح فتوقف. فكّ الملفين في
هذا المجلد الجديد. الأوامر التالية تفترض أن الملفين في مجلد المنزل.

```bash
unzip -q "$HOME/Kidepolku-main.zip" -d "$BENCH_DIR"
unzip -q "$HOME/neon3b-plugin.zip" -d "$BENCH_DIR"
cd "$BENCH_DIR/Kidepolku-main"
export KIDEPOLKU_NEON_PLUGIN="$BENCH_DIR/plugin"
export KIDEPOLKU_OUTPUT="$BENCH_DIR/timings"
ls examples/neon_roihu.{py,sbatch}
ls "$KIDEPOLKU_NEON_PLUGIN"/{binary/neon3bplugin.so,parameters/Ne.atm.params}
```

إذا نقلت المجلدات مباشرة، تجاوز فك الضغط واضبط المسارات حسب مكانها.
يجب أن يشير مسار الإضافة إلى المجلد الذي يحتوي على `binary` و`parameters`.
يتحقق البرنامج من [بصمتي الملفين](NEON_M3.md) قبل تشغيل LAMMPS.

## ٢. تهيئة البرامج

استخدم Python بإصدار 3.11 أو أحدث يعمل مباشرة على عقد الحساب. يقرأ
الاختبار الشيفرة من `src` ولا يحتاج إلى تنزيل حزم. ابدأ من جلسة نظيفة.

```bash
module load gcc/15.2.0 openmpi/5.0.10
module load lammps/20260211
export KIDEPOLKU_LMP="$(command -v lmp)"
export KIDEPOLKU_PYTHON="$(command -v python3)"
"$KIDEPOLKU_PYTHON" -c 'import sys; print(sys.version); assert sys.version_info >= (3, 11)'
test -x "$KIDEPOLKU_LMP" && echo "$KIDEPOLKU_LMP"
```

هذا مثال من [دليل CSC](https://docs.csc.fi/apps/lammps/). لم نتحقق من
توافق نسخة المركز مع الإضافة. تحتاج الإضافة إلى نسخة MPI تدعم
`PLUGIN` ومكتبات متوافقة. استُخدمت نسخة 22 Jul 2025 Update 3 في الدراسة.
إذا تعذّر تحميل الوحدة أو كان Python قديمًا، حدّد مسارات البرامج المتوافقة
المتاحة لمشروعك وحمّل وحداتها قبل الإرسال. لا تستبدل ملفات الإضافة
ولا تتجاهل فشل التحميل. لا تشغّل المحاكاة على عقدة الدخول.

## ٣. ابدأ بخطوة واحدة

من داخل مجلد المشروع أرسل **اختبار التوافق فقط** على ثماني عمليات MPI.

```bash
sbatch --account="$CSC_PROJECT" --partition=test --time=00:15:00 \
  --ntasks=8 examples/neon_roihu.sbatch --probe-only
squeue --me
```

يعرض Slurm رقم المهمة. اقرأ ملف `neon-p10-رقم_المهمة.log` في المجلد
الحالي. انتظر اكتمال المهمة وظهور `PASS probe`. تحذير قلة العينات
متوقع لأننا نقيس الزمن. إذا ظهر `STOP` أو انتهى الوقت أو غابت علامة
النجاح، توقف وراجع `FAILED.txt` و`probe/screen.txt` وسجل Slurm.
لا ترسل الاختبارات التالية قبل حل المشكلة.

## ٤. قياس السرعة

اختر قيمة واحدة من 1 أو 8 أو 32 أو 64 في كل مرة. كرّر الأمر بعد نجاح
كل مهمة. ابدأ بنواة واحدة للحصول على الزمن المرجعي ثم اختبر العدد الذي
تريد مقارنته. قد يستغرق قياس M3 على نواة واحدة أكثر من ست ساعات.

```bash
RANKS=1
sbatch --account="$CSC_PROJECT" --ntasks="$RANKS" examples/neon_roihu.sbatch
```

كل مهمة تعيد فحص التوافق على العدد المطلوب ثم تشغّل 2000 خطوة لكل من
M1 وM3 عند P10 مع 4000 ذرة. يجب أن تظهر `PASS probe` و`PASS M1`
و`PASS M3`. يطبع سجل Slurm مسارًا مختلفًا لكل مهمة.
نجاح اختبار التوافق وحده لا يكفي لقياس التسريع.

## ٥. جمع النتائج

بعد اكتمال القياسات نفّذ الأمر التالي من مجلد المشروع. استخدم مجلدًا
يضم نتيجة ناجحة واحدة لكل عدد عمليات. عند إعادة الاختبار مرّر المسارات
الناجحة المطلوبة فقط بدلًا من النمط العام.

```bash
results=()
for marker in "$KIDEPOLKU_OUTPUT"/p10-r*/results/complete; do
    if [[ -f "$marker" ]]; then results+=("${marker%/complete}"); fi
done
PYTHONPATH="$PWD/src" "$KIDEPOLKU_PYTHON" examples/neon_roihu.py \
  --summarize "${results[@]}" > "$BENCH_DIR/summary.txt" && cat "$BENCH_DIR/summary.txt"
```

- تعني `HOLD` أن هذا الخيار لا يحقق شروط المتابعة أو أنه خط الأساس.
  تعني `REVIEW` أنه مرشح للمراجعة. الميزانية المقترحة **20 ألف ساعة
  نواة** مع احتياط 25% ضمنها، وأقل من 24 ساعة للتكرار. راجع
  [طريقة الحساب](NEON_PRESSURE.md#roihu-benchmark) والرصيد الفعلي أولًا.
- أعد ملف `summary.txt`، وسجلات `neon-p10-*.log` وملفات `timing.json`
  و`log.lammps` لكل من `probe` و`M1` و`M3`. احتفظ بمجلدات `results`
  كاملة على Roihu لإعادة فحص البصمات. عند الفشل أعد كذلك `FAILED.txt`
  و`screen.txt` إن وُجدا.
- راجع نسخ السجلات قبل مشاركتها واحذف منها المسارات الشخصية واسم
  الحساب وأرقام المشروع. احتفظ بالأصول دون تعديل. لا ترسل الإضافة
  أو بيانات الدخول. لا تدخل أزمنة المهام الفاشلة في التقدير.
