"use strict";

// The page is written in English. In Arabic, every text that has a translation here is
// exchanged as it appears. Results, engine messages and study text are never changed.
const StudioText = (() => {
  const key = "kidepolku.studio.language";
  const ar = {
    // Frame
    "Studio": "الاستوديو", "Mode": "الوضع", "General": "عام", "All tools": "كل الأدوات",
    "Workspace": "مساحة العمل", "Language": "اللغة", "Projects": "المشاريع", "Results": "النتائج",
    "Analyze": "التحليل", "Learn": "التعلّم", "Classroom": "الصف", "Engines": "المحركات",
    "Connecting": "جارٍ الاتصال", "Offline session": "جلسة دون إنترنت", "Local session": "جلسة محلية",
    "Offline preview": "معاينة دون إنترنت", "Disconnected": "انقطع الاتصال", "Quick guide": "دليل سريع",
    "Close": "إغلاق", "Close dialog": "إغلاق النافذة", "Loading…": "جارٍ التحميل…", "Opening…": "جارٍ الفتح…",
    "Study language": "لغة الدراسة", "Specialist workspace": "مساحة متخصصة",
    // First page, tools of the engines and the box in 3D
    "Add a molecule": "إضافة جزيء", "All": "الكل", "All tools of the engines": "كل أدوات المحركات",
    "Asking the engines for their tools…": "أسأل المحركات عن أدواتها…",
    "Box of {0} atoms. Drag to rotate, scroll to zoom.": "صندوق من {0} ذرة. اسحب للتدوير ومرّر للتكبير.", "Build a simulation": "ابنِ محاكاة",
    "Calculated by GROMACS. Kidepolku passed the files and did not check the result.": "حسبها GROMACS. مرّر Kidepolku الملفات ولم يتحقق من النتيجة.",
    "Check and open": "فحص وفتح", "Choose a tool": "اختر أداة",
    "Choose an engine to see its saved structures move.": "اختر محركاً لترى حركة البنى المحفوظة.", "Chosen tool": "الأداة المختارة",
    "Command, files and messages": "الأمر والملفات والرسائل",
    "Complete the line with the manual. Press Check before you run.": "أكمل السطر بمساعدة الدليل، ثم اضغط فحص قبل التشغيل.",
    "Cutoff (nm)": "مسافة القطع (nm)", "Description by GROMACS": "شرح GROMACS للأداة",
    "Each engine describes its own tools. Choose one to read what it does and how to use it here.": "كل محرك يصف أدواته بنفسه. اختر أداة لتقرأ عملها وطريقة استعمالها هنا.",
    "Engine that ran it": "المحرك الذي شغّلها", "Engines on this computer": "المحركات على هذا الحاسوب",
    "Every tool that the engines offer.": "كل أداة توفرها المحركات.",
    "Find a compound, look at it in 3D and calculate its energy or spectrum.": "ابحث عن مركب، وشاهده بشكل ثلاثي الأبعاد، واحسب طاقته أو طيفه.",
    "Finished simulations": "المحاكاة المنتهية", "Finished study": "الدراسة المنتهية", "First page": "الصفحة الأولى",
    "Fixed pressure (NPT)": "ضغط ثابت (NPT)", "Fixed volume (NVT)": "حجم ثابت (NVT)", "Groups of this study": "مجموعات هذه الدراسة",
    "Groups, in the order the tool asks": "المجموعات بالترتيب الذي تطلبه الأداة", "Installed": "مثبّت", "Manual of the engine": "دليل المحرك",
    "Molecules and energies": "الجزيئات والطاقات", "Name of the molecule": "اسم الجزيء",
    "None yet. Build one above.": "لا يوجد شيء بعد. ابنِ محاكاة في الأعلى.", "Not installed on this computer": "غير مثبّت على هذا الحاسوب",
    "Nothing matches. Try another word, in English or Arabic, or choose a topic.": "لا توجد نتائج. جرّب كلمة أخرى بالعربية أو الإنجليزية، أو اختر موضوعاً.",
    "Number of molecules": "عدد الجزيئات", "Open the simulation page": "افتح صفحة المحاكاة", "Options": "الخيارات", "Play": "تشغيل الحركة",
    "Progress of the run": "تقدم التشغيل", "Put it into my study": "أضفها إلى دراستي", "Remove": "إزالة", "Result of {0}": "نتيجة {0}",
    "Run tool": "تشغيل الأداة", "Running…": "جارٍ التشغيل…", "Saved in": "محفوظ في", "Saved structure": "البنية المحفوظة",
    "Search the tools": "البحث في الأدوات", "Search, for example viscosity or msd": "ابحث، مثلاً: لزوجة أو msd", "Show more": "عرض المزيد",
    "Simulation language": "لغة المحاكاة", "The box in 3D": "الصندوق بشكل ثلاثي الأبعاد",
    "The list comes from another computer, so you can read it here and use it where the engine is installed.": "القائمة مأخوذة من حاسوب آخر، فيمكنك قراءتها هنا واستعمال الأداة حيث يكون المحرك مثبّتاً.",
    "The same study as text": "الدراسة نفسها كنص", "This browser cannot show 3D.": "هذا المتصفح لا يعرض الشكل ثلاثي الأبعاد.",
    "This tool reads a finished simulation. Run one first, then come back.": "تقرأ هذه الأداة محاكاة منتهية. شغّل محاكاة أولاً ثم عد إلى هنا.",
    "Time after warming (ps)": "المدة بعد التسخين (ps)", "What do you want to calculate?": "ماذا تريد أن تحسب؟",
    "What do you want to do?": "ماذا تريد أن تفعل؟", "Word of the study": "الكلمة في الدراسة",
    "Write any mixture once and run it on LAMMPS, OpenMM and GROMACS.": "اكتب أي خليط مرة واحدة وشغّله على LAMMPS وOpenMM وGROMACS.",
    "{0} is not installed on this computer.": "{0} غير مثبّت على هذا الحاسوب.",
    "{0}, by GROMACS, not checked": "{0}، من GROMACS، غير متحقق منها", "{0} tools": "{0} أداة",
    "{0} tools of {1} engines, with search, description and use.": "{0} أداة من {1} محركاً، مع البحث والشرح وطريقة الاستعمال.", "Tools": "الأدوات",
    "Checked": "متحقق منها", "Runs here": "تعمل هنا", "Python": "بايثون", "Input file": "ملف إدخال",
    "Native LAMMPS lines can read parameter files, such as Si.tersoff, Si.sw or a table.": "يمكن لأسطر LAMMPS الأصلية أن تقرأ ملفات المعاملات، مثل Si.tersoff أو Si.sw أو جدول.",
    "Test the native lines": "افحص الأسطر الأصلية", "Calculating the starting structure…": "أحسب البنية الابتدائية…",
    "General check of the native lines": "الفحص العام للأسطر الأصلية", "Starting structure": "البنية الابتدائية", "without them": "بدون الأسطر", "with them": "مع الأسطر",
    "Potential energy (kJ/mol)": "طاقة الوضع (kJ/mol)",
    "The force changes on {0} of {1} atoms, by {2} kJ/mol/nm at most.": "تتغير القوة على {0} من {1} ذرة، وأكبر تغير {2} kJ/mol/nm.",
    "This is very strong. Check the units. {0} reads {1} here.": "هذا التغير قوي جداً. راجع الوحدات. يقرأ {0} هنا: {1}.",
    "A small displacement changes the energy by {0} kJ/mol. The forces say {1}.": "إزاحة صغيرة تغير الطاقة بمقدار {0} kJ/mol، بينما تقول القوى {1}.",
    "They change neither the energy nor the forces of the starting structure.": "لا تغير الطاقة ولا القوى في البنية الابتدائية.",
    "The forces follow from the energy.": "القوى متوافقة مع الطاقة.",
    "They add forces but no energy. This is right for friction, random forces and a constant push, and wrong for anything else.": "تضيف قوى دون طاقة. هذا صحيح للاحتكاك والقوى العشوائية والدفع الثابت، وخطأ في غير ذلك.",
    "The forces do not follow from the energy. Common reasons are a wrong table, one wrong unit, or a potential that is cut where it is not zero. Find the reason before you use these results.": "القوى لا تتوافق مع الطاقة. من الأسباب الشائعة جدول خاطئ، أو وحدة واحدة خاطئة، أو جهد مقطوع حيث لا تكون قيمته صفراً. ابحث عن السبب قبل أن تعتمد هذه النتائج.",
    "The effect is too small to compare the forces with the energy.": "التأثير أصغر من أن تُقارن فيه القوى بالطاقة.",
    "If a fix has an energy, this line adds it to the potential energy: {0}": "إذا كان لأمر fix طاقة، فهذا السطر يضيفها إلى طاقة الوضع: {0}",
    "This finds common mistakes. It is not a comparison with an independent result.": "يكشف هذا الفحص الأخطاء الشائعة، وليس مقارنة بنتيجة مستقلة.",
    "Written": "يكتبها البرنامج", "Kidepolku writes this itself. It was never compared with an independent result.": "يكتبها Kidepolku بنفسه، ولم تُقارن بنتيجة مستقلة.",
    "Kidepolku writes this itself and checks it.": "يكتبها Kidepolku بنفسه ويتحقق منها.",
    "Kidepolku starts it and keeps its files. It does not check the result.": "يشغّلها Kidepolku ويحفظ ملفاتها، ولا يتحقق من نتيجتها.",
    "Write it in a study. The line reaches the engine unchanged, and a general check measures its effect.": "اكتبها في دراستك. يصل السطر إلى المحرك كما هو، ويقيس فحص عام أثره.",
    "Use it in your own Python script.": "استعملها في برنامج بايثون خاص بك.",
    "Write it in the engine's own input file, then start the engine with: kidepolku tool": "اكتبها في ملف إدخال المحرك، ثم شغّل المحرك بالأمر: kidepolku tool",
    "Diffusion": "الانتشار", "Hydrogen bonds": "الروابط الهيدروجينية", "Water (SPC/E)": "ماء (SPC/E)", "Methanol": "ميثانول", "Ethanol": "إيثانول",
    "Acetone": "أسيتون", "Benzene": "بنزين حلقي", "Your own molecule (SMILES)": "جزيء من عندك (SMILES)", "Open the editor": "افتح المحرر",
    "Open the tools": "افتح الأدوات", "Open the workspace": "افتح مساحة العمل", "Description": "الوصف",
    // Compounds
    "Compounds": "المركبات", "Structure": "البنية", "Calculate": "الحساب", "Search online": "بحث على الإنترنت",
    "Compounds · Proteins · Peptides · PDB": "مركبات · بروتينات · ببتيدات · PDB", "Import file": "استيراد ملف",
    "Name": "الاسم", "Formula": "الصيغة", "Match complete name": "مطابقة الاسم الكامل",
    "Send prefixes to PubChem": "إرسال بداية الكلمة إلى PubChem", "Example library": "مكتبة الأمثلة",
    "Examples": "أمثلة", "Local examples from PubChem": "أمثلة محلية من PubChem", "Local only": "محلي فقط",
    "Search compounds": "البحث عن مركبات", "Search": "بحث", "Search suggestions": "اقتراحات البحث",
    "Previous page": "الصفحة السابقة", "Next page": "الصفحة التالية", "e.g. methane": "مثال: methane",
    "e.g. CH4": "مثال: CH4", "e.g. CCO": "مثال: CCO", "Recent": "الأحدث", "Example": "مثال", "Cached": "محفوظ",
    "Local": "محلي", "Prepared here": "حُضّر هنا", "Local geometry": "بنية محلية", "Local model": "نموذج محلي",
    "Examples and this tab": "الأمثلة وهذه الصفحة", "Local + cached pages": "الصفحات المحلية والمحفوظة",
    "Local + public PubChem": "محلي مع PubChem العام", "Searching…": "جارٍ البحث…",
    "Looking up PubChem records. Busy periods can take longer.": "جارٍ البحث في PubChem. قد يطول ذلك وقت الازدحام.",
    "PubChem busy": "خدمة PubChem مشغولة", "Try again": "إعادة المحاولة", "Search incomplete": "لم يكتمل البحث",
    "Search related names": "البحث عن أسماء قريبة",
    "Try another name, check formula capitalization or use SMILES.": "جرّب اسماً آخر، أو راجع الحروف الكبيرة في الصيغة، أو استعمل SMILES.",
    // Structure
    "Molecule": "الجزيء", "Compound details": "تفاصيل المركب", "Loading structures…": "جارٍ تحميل البنى…",
    "Preparing conformer…": "جارٍ تحضير الشكل الفراغي…", "Prepare 3D": "تحضير البنية ثلاثية الأبعاد",
    "Explore 3D": "استكشاف ثلاثي الأبعاد", "Drag to rotate": "اسحب للتدوير", "Scroll to zoom": "مرّر للتكبير",
    "Select atoms to measure": "اختر ذرات للقياس", "Atom selection": "اختيار الذرات", "Clear": "مسح",
    "Atom list": "قائمة الذرات", "Edit atom": "تعديل ذرة", "Undo": "تراجع", "Save XYZ": "حفظ XYZ",
    "Zoom in": "تكبير", "Zoom out": "تصغير", "Reset view": "إعادة العرض", "Show hydrogen atoms": "إظهار ذرات الهيدروجين",
    "Atom labels": "أسماء الذرات", "Select atoms": "اختيار ذرات", "Show measurement": "إظهار القياس",
    "Choose up to three atoms in order. A fourth starts a new measurement.": "اختر حتى ثلاث ذرات بالترتيب. تبدأ الرابعة قياساً جديداً.",
    "Rotate the molecule by dragging or using the arrow keys. Select atoms here or use the atom list.": "دوّر الجزيء بالسحب أو بمفاتيح الأسهم. اختر الذرات هنا أو من القائمة.",
    "Measurements use the displayed conformer. Runs use the whole molecule.": "تعتمد القياسات على الشكل المعروض، ويعتمد الحساب على الجزيء كله.",
    "Select another atom for distance.": "اختر ذرة أخرى لقياس المسافة.",
    "Select two atoms for distance or three for an angle.": "اختر ذرتين لقياس المسافة أو ثلاثاً لقياس الزاوية.",
    "Choose a structure. Check its source and stereochemistry.": "اختر بنية وراجع مصدرها وكيمياءها الفراغية.",
    "Choose a supported 3D structure.": "اختر بنية ثلاثية الأبعاد مدعومة.",
    "Checking the selected PubChem record…": "جارٍ فحص سجل PubChem المختار…", "Atom": "ذرة", "Reset": "إعادة",
    "Apply to copy": "تطبيق على نسخة", "Preview copy": "معاينة النسخة", "Charge": "الشحنة", "Conformer": "الشكل الفراغي",
    "Prepare ligand": "تحضير الرابط", "Geometry and source history": "البنية وتاريخ المصدر", "Parent": "الأصل", "Geometry": "البنية",
    // Import
    "Import a structure": "استيراد بنية", "Choose a length unit": "اختر وحدة الطول", "Nanometre (nm)": "نانومتر (nm)",
    "File coordinates": "إحداثيات الملف", "Open structure": "فتح البنية",
    "Choose the length unit declared by the XYZ source.": "اختر وحدة الطول التي يذكرها مصدر ملف XYZ.",
    "Open a local structure with 2–64 atoms (H, C, N, O, F). Include every hydrogen. Confirm a neutral singlet is appropriate. No database lookup.": "افتح بنية محلية من 2 إلى 64 ذرة (H وC وN وO وF) مع كل ذرات الهيدروجين. تأكد أن الحالة المتعادلة الأحادية مناسبة. لا يجري أي بحث في قواعد البيانات.",
    // Setup
    "Simulation setup": "إعداد الحساب", "Molecular preparation": "تحضير الجزيء", "Study": "الدراسة",
    "Single-point energy": "طاقة عند بنية ثابتة", "Geometry optimization": "تحسين البنية", "Optimize + frequencies": "تحسين البنية ثم الترددات",
    "Optimize + IR spectrum": "تحسين البنية ثم طيف الأشعة تحت الحمراء", "Dynamics in water": "ديناميكا في الماء", "Pre-optimization": "تحسين أولي",
    "None · use starting geometry": "لا شيء · استعمل البنية الابتدائية", "MMFF94 · in vacuum": "MMFF94 · في الفراغ", "Solvent": "المذيب",
    "None · gas phase": "لا شيء · طور غازي", "Implicit solvent · xTB ALPB": "مذيب ضمني · xTB ALPB", "Engine": "المحرك",
    "Compare engines": "مقارنة المحركات", "Engine tools": "أدوات المحركات", "Method": "الطريقة", "Basis set": "مجموعة الأساس",
    "Multiplicity": "التعددية", "1 · Singlet": "1 · أحادية", "Temperature (K)": "درجة الحرارة (K)", "Duration (ps)": "المدة (ps)",
    "Ensemble": "المجموعة الإحصائية", "Pressure (bar)": "الضغط (bar)", "Solute (mol/L)": "المذاب (mol/L)", "NaCl pairs": "أزواج NaCl",
    "Partial charges": "الشحنات الجزئية", "Conformer seed": "بذرة الشكل الفراغي", "Review calculation": "مراجعة الحساب",
    "Runs locally on this computer": "يعمل محلياً على هذا الحاسوب", "Checking the selected geometry…": "جارٍ فحص البنية المختارة…",
    "Compute energy and atomic forces at the displayed geometry. No relaxation.": "حساب الطاقة والقوى على الذرات عند البنية المعروضة دون تحريكها.",
    "Isolated RHF with a small basis. Check basis convergence before interpretation.": "‏RHF لجزيء معزول بمجموعة أساس صغيرة. راجع تقارب الأساس قبل تفسير النتيجة.",
    "No solvent · gas phase": "دون مذيب · طور غازي", "Explicit water · TIP3P": "ماء صريح · TIP3P", "A calculation is running. Follow it in Results.": "هناك حساب قيد التنفيذ. تابعه في النتائج.",
    "Local checks only. Select a model to review it. No calculation will start.": "فحص محلي فقط. اختر نموذجاً لمراجعته. لن يبدأ أي حساب.",
    "Work estimates count model evaluations. Runtime depends on hardware and convergence. Changing method or basis can change the result.": "تقدير العمل هو عدد مرات حساب النموذج. يعتمد الزمن على الجهاز وعلى التقارب، وقد تتغير النتيجة بتغيير الطريقة أو الأساس.",
    "Use these settings": "استعمال هذه الإعدادات", "Preview settings": "معاينة الإعدادات",
    // Review and results
    "Compound": "المركب", "Environment": "الوسط", "Seed": "البذرة", "Coordinates": "الإحداثيات", "Conditions": "الشروط", "Model": "النموذج",
    "Composition": "التركيب", "Electronic model": "النموذج الإلكتروني", "State": "الحالة", "Neutral singlet": "متعادل أحادي",
    "Checking structure and settings…": "جارٍ فحص البنية والإعدادات…", "Python request": "الطلب بلغة Python", "Study file for Linux": "ملف الدراسة لنظام Linux",
    "Save study file": "حفظ ملف الدراسة", "Run the same request on Linux with: kidepolku run kidepolku.study": "شغّل الطلب نفسه على Linux بالأمر: kidepolku run kidepolku.study",
    "Engine input": "ملف إدخال المحرك", "Initial gradient input": "إدخال التدرج الأول", "Run calculation": "تشغيل الحساب",
    "This starts a real local calculation on the whole molecule. Confirm the identity and model. Keep the terminal open.": "يبدأ هذا حساباً حقيقياً على الجزيء كله. تأكد من هوية الجزيء ومن النموذج، وأبقِ نافذة الأوامر مفتوحة.",
    "Running locally…": "يعمل محلياً…", "Running locally": "يعمل محلياً", "Leave the terminal open. You can close this dialog and return through Results.": "أبقِ نافذة الأوامر مفتوحة. يمكنك إغلاق هذه النافذة والعودة من النتائج.",
    "Run failed": "فشل التشغيل", "Results ready": "النتائج جاهزة", "Atoms": "الذرات", "Samples": "العينات", "Energy": "الطاقة",
    "Initial energy": "الطاقة الابتدائية", "Iterations": "التكرارات", "Heat of formation": "حرارة التكوين", "Initial geometry": "البنية الابتدائية",
    "Optimized geometry": "البنية المحسّنة", "Export CSV": "تصدير CSV", "Result + provenance": "النتيجة مع مصدرها", "Add to project": "إضافة إلى مشروع",
    "Back to results": "العودة إلى النتائج", "Calculation settings": "إعدادات الحساب", "Local results": "النتائج المحلية", "Recorded examples": "أمثلة مسجلة",
    "Reading your run folder…": "جارٍ قراءة مجلد النتائج…", "Compound, engine, method or run ID": "مركب أو محرك أو طريقة أو رقم تشغيل", "Find a result": "البحث عن نتيجة",
    "Refresh": "تحديث", "From your output folder. Opening a result never starts a calculation.": "من مجلد النتائج. فتح نتيجة لا يبدأ أي حساب.",
    "Failed": "فشل", "Complete": "مكتمل", "Running": "قيد التنفيذ", "No matching results.": "لا توجد نتائج مطابقة.",
    "No runs here yet. Select a compound and review a calculation.": "لا توجد حسابات بعد. اختر مركباً وراجع حساباً.", "Pause": "إيقاف مؤقت", "Play mode": "تشغيل الاهتزاز",
    "Wavenumber (cm⁻¹)": "العدد الموجي (cm⁻¹)", "Time (ps)": "الزمن (ps)",
    // Modes
    "Choose a Studio mode": "اختر وضع الاستوديو", "Close mode picker": "إغلاق اختيار الوضع",
    "Start with the tools for your field. Switch back to General for the full workspace.": "ابدأ بأدوات مجالك. عُد إلى الوضع العام لمساحة العمل الكاملة.",
    "Switching closes the current analysis. Export unsaved results first. Your compound and saved runs stay available.": "يغلق التبديل التحليل الحالي. صدّر النتائج غير المحفوظة أولاً. يبقى المركب والحسابات المحفوظة متاحة.",
    "Remember my mode on this browser": "تذكّر الوضع في هذا المتصفح", "Browser storage is unavailable. The mode applies to this page only.": "تخزين المتصفح غير متاح. ينطبق الوضع على هذه الصفحة فقط.",
    "All tools, projects, results and classroom.": "كل الأدوات والمشاريع والنتائج والصف.", "Proteins": "البروتينات",
    "Explore a fold, prepare a chain and inspect binding sites.": "استكشف الطي، وحضّر سلسلة، وافحص مواقع الارتباط.", "Explore ubiquitin": "استكشاف ubiquitin",
    "Prepare a protein": "تحضير بروتين", "Protein in water": "بروتين في الماء", "Analyze a trajectory": "تحليل مسار", "Explore the BRD4 pocket": "استكشاف جيب BRD4",
    "Inspect a complex PDB": "فحص معقد PDB", "Molecular dynamics": "الديناميكا الجزيئية", "Inspect trajectories, thermodynamics and transport.": "افحص المسارات والخواص الحرارية والانتقال.",
    "Explore argon": "استكشاف الأرغون", "Equilibration & stability": "التوازن والاستقرار", "Diffusion replicas": "نسخ الانتشار", "LAMMPS log": "سجل LAMMPS",
    "GROMACS energy": "طاقة GROMACS", "LAMMPS trajectory": "مسار LAMMPS", "PDB + DCD trajectory": "مسار PDB + DCD", "OpenMM state CSV": "ملف حالة OpenMM", "Peptides": "الببتيدات",
    "Study backbone angles, secondary structure and hydrogen bonds.": "ادرس زوايا الهيكل والبنية الثانوية والروابط الهيدروجينية.", "Practice on ubiquitin": "تدريب على ubiquitin",
    "Open a peptide trajectory": "فتح مسار ببتيد", "Protein–ligand": "بروتين ورابط", "Prepare a ligand, compare poses and follow motion in a pocket.": "حضّر رابطاً، وقارن الوضعيات، وتابع الحركة داخل الجيب.",
    "Explore BRD4 + JQ1": "استكشاف BRD4 + JQ1", "Open a complex PDB": "فتح معقد PDB", "Prepare a ligand": "تحضير رابط", "Dock and simulate": "إرساء ومحاكاة", "Ligand stability": "استقرار الرابط",
    "Pocket dynamics": "ديناميكا الجيب", "Interaction map": "خريطة التفاعلات", "Water bridges": "جسور الماء", "Compare replicas": "مقارنة النسخ", "Quantum chemistry": "كيمياء الكم",
    "Calculate molecular energies, optimize geometry and inspect spectra.": "احسب طاقات الجزيئات، وحسّن البنى، وافحص الأطياف.", "Back to analysis": "العودة إلى التحليل",
    "Simulate a simple fluid": "محاكاة مائع بسيط", "Simulate in water": "محاكاة في الماء", "Select a database compound in General before running in water.": "اختر مركباً من قاعدة البيانات في الوضع العام قبل المحاكاة في الماء.",
    // Fluids
    "Simple fluids": "الموائع البسيطة", "Simple fluid": "مائع بسيط", "Substance": "المادة", "Argon": "أرغون", "Krypton": "كريبتون", "Xenon": "زينون", "Methane": "ميثان",
    "Density (g/cm³)": "الكثافة (g/cm³)", "Hold fixed": "المقدار المثبّت", "Volume (NVT)": "الحجم (NVT)", "Pressure (NPT)": "الضغط (NPT)", "Energy (NVE)": "الطاقة (NVE)",
    "Pressure (MPa)": "الضغط (MPa)", "Timestep (fs)": "الخطوة الزمنية (fs)", "Cores": "الأنوية", "All installed engines": "كل المحركات المثبتة", "Check study": "فحص الدراسة",
    "Install OpenMM, LAMMPS or GROMACS first. See Engines for setup.": "ثبّت OpenMM أو LAMMPS أو GROMACS أولاً. انظر صفحة المحركات.", "Checking…": "جارٍ الفحص…", "Ready to run": "جاهزة للتشغيل",
    "Change these settings first": "غيّر هذه الإعدادات أولاً", "OK": "سليم", "Note": "ملاحظة", "Problem": "مشكلة", "Box side": "ضلع الصندوق", "Steps": "الخطوات", "Study file": "ملف الدراسة",
    "Run study": "تشغيل الدراسة", "Edit as text": "تعديل كنص", "On Linux: kidepolku run fluid.study": "على Linux: kidepolku run fluid.study", "Start the installed app to run a fluid simulation.": "شغّل التطبيق المثبت لتنفيذ محاكاة مائع.",
    "Study and results": "الدراسة والنتائج", "One liquid or gas, three engines": "سائل أو غاز واحد وثلاثة محركات",
    "Choose the state on the left and check it. The same study then runs on LAMMPS, OpenMM or GROMACS, and you can compare them.": "اختر الحالة في الجانب ثم افحصها. تعمل الدراسة نفسها على LAMMPS أو OpenMM أو GROMACS ويمكنك مقارنتها.",
    "The model is a Lennard-Jones fluid, cut off and shifted at 2.5 σ. It suits noble gases and methane.": "النموذج مائع لينارد-جونز مقطوع ومزاح عند 2.5 σ. يناسب الغازات النبيلة والميثان.",
    "Average": "المتوسط", "Unit": "الوحدة", "Temperature": "درجة الحرارة", "Pressure": "الضغط", "Density": "الكثافة", "Potential energy per atom": "طاقة الوضع لكل ذرة", "Potential energy per mole": "طاقة الوضع لكل مول",
    "Potential energy of the box (kJ/mol)": "طاقة وضع الصندوق (kJ/mol)", "Kinetic energy of the box (kJ/mol)": "الطاقة الحركية للصندوق (kJ/mol)", "Plotted quantity": "المقدار المرسوم",
    "A value without ± drifted or has too few independent samples. Run longer.": "القيمة التي لا تحمل ± انجرفت أو كانت عيناتها المستقلة قليلة. أطل مدة التشغيل.",
    "Distance (nm)": "المسافة (nm)", "Radial distribution g(r)": "التوزيع القطري g(r)", "Save results JSON": "حفظ النتائج JSON", "Stopped": "أُوقفت", "Stop": "إيقاف", "Stopping…": "جارٍ الإيقاف…",
    // Engines
    "Engines & tools": "المحركات والأدوات", "Check again": "إعادة الفحص", "Find an engine": "البحث عن محرك", "Checking local engines…": "جارٍ فحص المحركات المحلية…",
    "Browse all supported tools. Detection checks local requirements without starting a calculation.": "تصفّح كل الأدوات المدعومة. يفحص الكشف المتطلبات المحلية دون بدء أي حساب.",
    "No matching engines. Clear the search to see all tools.": "لا يوجد محرك مطابق. امسح البحث لرؤية كل الأدوات.", "Detected": "موجود", "Not detected": "غير موجود", "not detected": "غير موجود", "Setup": "الإعداد",
    "Simulation": "المحاكاة", "Docking": "الإرساء", "Analyze data": "تحليل البيانات", "Setup & requirements": "الإعداد والمتطلبات", "Run argon check": "تشغيل فحص الأرغون", "Local engine check": "فحص المحرك محلياً",
    "Argon, krypton, xenon or methane at your temperature, density or pressure. Compare engines.": "أرغون أو كريبتون أو زينون أو ميثان عند الحرارة والكثافة أو الضغط الذي تختاره، مع مقارنة المحركات.",
    "Peptide in water": "ببتيد في الماء", "Build the topology, solvate, add ions and minimize. Review before short NVT.": "ابنِ الطوبولوجيا، وأضف الماء والأيونات، واخفض الطاقة. راجع قبل تشغيل NVT قصير.",
    "Molecular preparation · water dynamics": "تحضير الجزيء · ديناميكا الماء", "Select a fixed form, ions, TIP3P, Sage and NVT or cubic NPT.": "اختر الشكل الثابت والأيونات وTIP3P وSage ثم NVT أو NPT مكعباً.",
    "Inspect a PDB, choose a chain and review preparation.": "افحص ملف PDB واختر سلسلة وراجع التحضير.", "Explore a saved run. New runs require OpenMM and PDBFixer.": "استكشف تشغيلاً محفوظاً. يحتاج التشغيل الجديد إلى OpenMM وPDBFixer.",
    "State CSV": "ملف الحالة CSV", "Read time, energy, temperature, density or volume.": "قراءة الزمن والطاقة ودرجة الحرارة والكثافة أو الحجم.", "Energy XVG": "طاقة XVG", "Thermodynamic log": "سجل الخواص الحرارية",
    "Read a labelled Kidepolku GROMACS energy file.": "قراءة ملف طاقة GROMACS الذي كتبه Kidepolku.", "Read a supported thermo table with explicit units.": "قراءة جدول thermo مدعوم بوحدات صريحة.",
    "Custom dump trajectory": "مسار dump", "Explore positions, motion and radial distributions.": "استكشف المواضع والحركة والتوزيع القطري.", "Compare independent trajectory files.": "قارن ملفات مسارات مستقلة.",
    "Inspect windows, drift and uncertainty.": "افحص النوافذ والانجراف والارتياب.", "Choose a form, build 3D and inspect charges.": "اختر الشكل، وابنِ البنية ثلاثية الأبعاد، وافحص الشحنات.", "Dock and inspect poses": "الإرساء وفحص الوضعيات",
    "Review the BRD4 search box and settings before running Vina.": "راجع صندوق البحث في BRD4 والإعدادات قبل تشغيل Vina.", "Engine version": "إصدار المحرك", "Initial → final": "البداية ← النهاية", "Total energy change": "تغيّر الطاقة الكلية",
    "Output folder": "مجلد النتائج", "Save series CSV": "حفظ السلسلة CSV", "Save check JSON": "حفظ الفحص JSON", "View input files": "عرض ملفات الإدخال", "Generated locally. No engine was started.": "وُلّدت محلياً. لم يبدأ أي محرك.",
    "Python packages in this session": "حزم Python في هذه الجلسة",
    "Restart Studio after changing PATH or Python packages. The portable Windows app uses its own Python environment.": "أعد تشغيل الاستوديو بعد تغيير PATH أو حزم Python. لتطبيق Windows المحمول بيئة Python خاصة به.",
    // The language page
    "Kidepolku language": "لغة Kidepolku", "Write the study once. It is translated for each engine and checked before it runs.": "اكتب الدراسة مرة واحدة. تُترجم لكل محرك وتُفحص قبل تشغيلها.",
    "Any mixture of molecules": "أي خليط من الجزيئات", "Energy and forces of a molecule": "طاقة جزيء والقوى عليه", "Geometry and infrared spectrum": "البنية وطيف الأشعة تحت الحمراء", "One molecule in water": "جزيء واحد في الماء",
    "Start from an example": "ابدأ من مثال", "Open study": "فتح دراسة", "Save study": "حفظ الدراسة", "Add file": "إضافة ملف", "Text of the study": "نص الدراسة", "Answers": "الأجوبة",
    "Check": "فحص", "Show native files": "عرض الملفات الأصلية", "Native files": "الملفات الأصلية", "Words": "الكلمات", "Saved": "المحفوظات",
    "Put the cursor on a line to read what its word means.": "ضع المؤشر على سطر لقراءة معنى كلمته.", "Change the study first": "غيّر الدراسة أولاً", "Go to line {0}": "اذهب إلى السطر {0}",
    "Not installed": "غير مثبت", "The study with every default written out": "الدراسة مع كتابة كل القيم التلقائية", "Use this text": "استعمال هذا النص",
    "Native files of one engine": "الملفات الأصلية لمحرك واحد", "Translating…": "جارٍ الترجمة…", "Nothing is replaced silently. Change the study or choose another engine.": "لا يُستبدل شيء دون علمك. غيّر الدراسة أو اختر محركاً آخر.",
    "Word": "الكلمة", "Value": "القيمة", "File": "الملف", "Native line": "السطر الأصلي", "{0} characters": "{0} حرفاً", "Only the start is shown. The run folder holds the whole file.": "تظهر البداية فقط. الملف الكامل في مجلد التشغيل.",
    "Save this file": "حفظ هذا الملف", "Each word of the study and the native line that carries it.": "كل كلمة في الدراسة والسطر الأصلي الذي يحملها.", "Files": "الملفات", "Commands": "الأوامر",
    "Quantity": "المقدار", "did not finish.": "لم يكتمل.", "was left out.": "استُبعد.",
    "Largest difference between engines: {0} combined standard errors.": "أكبر فرق بين المحركات: {0} من الخطأ المعياري المشترك.", "This is more than chance allows. Do not pool these results.": "هذا أكبر مما تسمح به الصدفة. لا تدمج هذه النتائج.",
    "Total energies of the engines differ by at most {0} kJ/mol.": "أكبر فرق في الطاقة الكلية بين المحركات هو {0} kJ/mol.", "starting energy against the independent reference (kJ/mol)": "الطاقة الابتدائية مقابل المرجع المستقل (kJ/mol)",
    "Term": "الحد", "Reference": "المرجع", "Allowed difference": "الفرق المسموح", "bonds": "الروابط", "angles": "الزوايا", "torsions": "زوايا الالتواء", "lennard-jones": "لينارد-جونز", "coulomb": "كولوم",
    "Stages": "المراحل", "methods and notes": "الطرق والملاحظات", "Open its text in the editor": "فتح نصها في المحرر", "All samples, structures and engine files are in": "كل العينات والبنى وملفات المحرك في",
    "The run did not finish": "لم يكتمل التشغيل", "{0} s so far. The run continues while Studio is open.": "مضت {0} ثانية. يستمر التشغيل ما دام الاستوديو مفتوحاً.", "Kind of study": "نوع الدراسة",
    "Words of the language": "كلمات اللغة", "Finished studies": "الدراسات المكتملة", "Nothing has run yet.": "لم يُشغّل شيء بعد.", "Input files": "ملفات الإدخال",
    "A study can name these files: XYZ, SDF, MOL, PDB, or a basis set in the NWChem format.": "يمكن للدراسة أن تذكر هذه الملفات: XYZ أو SDF أو MOL أو PDB، أو مجموعة أساس بصيغة NWChem.", "No files yet. Use Add file.": "لا توجد ملفات بعد. استعمل زر إضافة ملف.",
    "No results yet": "لا نتائج بعد", "Check the study, then run it.": "افحص الدراسة ثم شغّلها.", "Start here": "ابدأ من هنا", "Start the installed app to write a study.": "شغّل التطبيق المثبت لكتابة دراسة.",
    "Change the example on the left, or write your own study. Then press Check.": "غيّر المثال في المحرر أو اكتب دراستك، ثم اضغط فحص.",
    "Any molecule can be written as a table, as SMILES or as an SDF file. A method that an engine does not have is refused, never replaced.": "يمكن كتابة أي جزيء كجدول أو بصيغة SMILES أو كملف SDF. الطريقة التي لا يملكها المحرك تُرفض ولا تُستبدل أبداً.",
    "Showing the seeded 3D model. No minimization applied.": "يظهر النموذج المولّد من البذرة. لم تُخفض طاقته.",
    "Showing the MMFF94 starting geometry. Select None to restore the seed geometry.": "تظهر البنية الابتدائية من MMFF94. اختر لا شيء للعودة إلى بنية البذرة.",
    "Select an implicit solvent for xTB. For a water box, choose Dynamics in water.": "اختر مذيباً ضمنياً مع xTB. لصندوق ماء اختر ديناميكا في الماء.",
    "Spectra require a separate geometry optimization in vacuum.": "تحتاج الأطياف إلى تحسين مستقل للبنية في الفراغ.",
    "Native tight optimization.": "تحسين دقيق داخل المحرك.", "Recheck the final forces. A local minimum is not guaranteed.": "أعد فحص القوى النهائية. لا يُضمن الوصول إلى نهاية صغرى محلية.",
    "No verified database identity. Check charge, multiplicity and stereochemistry.": "لا توجد هوية مؤكدة في قاعدة بيانات. راجع الشحنة والتعددية والكيمياء الفراغية.",
    "PM7 heat of formation and forces. Do not compare with total electronic energies.": "حرارة التكوين والقوى من PM7. لا تقارنها بالطاقات الإلكترونية الكلية.",
    "Optimize a neutral molecule with 2–12 atoms, then evaluate six gradients per atom. Unscaled harmonic wavenumbers in cm⁻¹.": "حسّن جزيئاً متعادلاً من 2 إلى 12 ذرة، ثم احسب ستة تدرجات لكل ذرة. أعداد موجية توافقية دون معامل تصحيح، بوحدة cm⁻¹.",
    "Optimize 2–12 atoms, then compute intensities from dipole changes at six displacements per atom.": "حسّن بنية من 2 إلى 12 ذرة، ثم احسب الشدات من تغيّر عزم ثنائي القطب عند ست إزاحات لكل ذرة.",
    "Using Studio": "استعمال الاستوديو", "Practice without code": "تدريب دون كتابة شيفرة", "1   Find a structure": "1   ابحث عن بنية", "2   Inspect the conformer": "2   افحص الشكل الفراغي", "3   Review before running": "3   راجع قبل التشغيل",
    "Total energy": "الطاقة الكلية", "Largest force": "أكبر قوة", "Dipole": "عزم ثنائي القطب", "Energy change": "تغيّر الطاقة",
    // Search, simulate, results and the guide
    "Home": "الرئيسية",
    "Simulate": "حاكِ",
    "Simulate {0}": "حاكِ {0}",
    "More": "المزيد",
    "Pages": "الصفحات",
    "Language editor": "محرر اللغة",
    "Guide": "الدليل",
    "Find a molecule or a protein": "ابحث عن جزيء أو بروتين",
    "Recent results": "آخر النتائج",
    "Engines and topics": "المحركات والمواضيع",
    "Name, formula, SMILES or PDB ID": "اسم أو صيغة أو SMILES أو رقم PDB",
    "For example": "مثلاً",
    "Open": "افتح",
    "Open a file": "افتح ملفاً",
    "Start the installed app to search and simulate.": "شغّل التطبيق المثبت للبحث والمحاكاة.",
    "Read as": "قُرئ على أنه",
    "PDB ID": "رقم PDB",
    "UniProt number": "رقم UniProt",
    "Search sends your text to PubChem, UniProt and the PDB. Nothing is sent while you type.": "يرسل البحث نصك إلى PubChem وUniProt وPDB. لا يُرسل شيء أثناء الكتابة.",
    "This session is offline. Examples, saved records, SMILES and your files still work.": "هذه الجلسة دون إنترنت. تعمل الأمثلة والسجلات المحفوظة وSMILES وملفاتك.",
    "This session is offline. Only examples and saved records are searched.": "هذه الجلسة دون إنترنت. يشمل البحث الأمثلة والسجلات المحفوظة فقط.",
    "This session is offline. The record opens if it was saved here before.": "هذه الجلسة دون إنترنت. يُفتح السجل إذا كان محفوظاً هنا من قبل.",
    "Your own SMILES. Nothing is sent to a database.": "‏SMILES من عندك. لا يُرسل شيء إلى أي قاعدة بيانات.",
    "Nothing found": "لا توجد نتائج",
    "{0} found": "عدد النتائج {0}",
    "{0} found · page {1}": "عدد النتائج {0} · الصفحة {1}",
    "Next": "التالي",
    "Previous": "السابق",
    "Retry": "إعادة المحاولة",
    "Related names": "أسماء قريبة",
    "Complete name": "الاسم الكامل",
    "PDB structures": "بنى PDB",
    "PubChem is busy. It goes on in {0} s.": "خدمة PubChem مشغولة. يستمر البحث بعد {0} ثانية.",
    "PubChem is busy. Try again in {0} s.": "خدمة PubChem مشغولة. أعد المحاولة بعد {0} ثانية.",
    "PubChem paused requests.": "أوقفت PubChem الطلبات مؤقتاً.",
    "Looking for structures…": "أبحث عن بنى…",
    "Experimental structure": "بنية تجريبية",
    "From the PDB. It may hold only a part of the protein.": "من PDB. قد تحتوي على جزء من البروتين فقط.",
    "The PDB has no structure of this protein.": "لا توجد في PDB بنية لهذا البروتين.",
    "Predicted model": "نموذج متوقَّع",
    "From AlphaFold. A prediction, not an experiment.": "من AlphaFold. توقّع حاسوبي وليس تجربة.",
    "Linked PDB entry": "سجل PDB المرتبط",
    "Retrieving {0}…": "أجلب {0}…",
    "Back to protein": "العودة إلى البروتين",
    "Ribbon": "شريط",
    "Sticks": "عيدان",
    "Fit": "ملء الإطار",
    "Save PDB": "حفظ PDB",
    "Save FASTA": "حفظ FASTA",
    "Structures for the parent accession": "بنى هذا البروتين",
    "A linked structure may contain only part of the sequence, other chains or a complex. Check residue coverage separately.": "قد تحتوي البنية على جزء من التسلسل أو على سلاسل أخرى أو على معقد. راجع البقايا الموجودة فيها.",
    "Annotated peptides": "الببتيدات المسجلة",
    "One-based positions on the parent. Sequence fragments omit chemical modifications and crosslinks.": "المواضع مرقمة من 1 على البروتين الأصل. لا تشمل القطع التعديلات الكيميائية والروابط المتصالبة.",
    "Source, retrieval time and SHA-256": "المصدر ووقت الجلب وSHA-256",
    "Preview of the first deposited model. Alternate sites may be hidden. Save PDB retains the complete source file.": "معاينة النموذج الأول المودع. قد تكون المواضع البديلة مخفية. يحفظ زر حفظ PDB الملف الأصلي كاملاً.",
    "Preview unavailable. Save the original PDB to inspect it locally.": "المعاينة غير متاحة. احفظ ملف PDB الأصلي لفحصه.",
    "Switch to General to open this compound? This closes your current analysis. Export unsaved results first.": "الانتقال إلى الوضع العام لفتح هذا المركب؟ يغلق هذا التحليل الحالي. صدّر النتائج غير المحفوظة أولاً.",
    "Online databases": "قواعد البيانات على الإنترنت",
    "Close online search": "إغلاق البحث",
    "Public database query": "نص البحث في قواعد البيانات",
    "Compound search type": "نوع البحث عن المركب",
    "Find exact records": "ابحث عن الاسم الكامل",
    "Looking up names…": "أبحث عن الأسماء…",
    "Submit to search PubChem": "اضغط بحث للبحث في PubChem",
    "Name suggestions · select or submit your own": "اقتراحات أسماء · اختر أو اكتب اسمك",
    "Live hints unavailable. Submit to search.": "الاقتراحات غير متاحة. اضغط بحث.",
    "Try": "جرّب",
    "Only pressing Search or Enter sends this query to PubChem. Keep confidential inputs offline.": "لا يُرسل النص إلى PubChem إلا بعد الضغط على بحث أو Enter. لا ترسل بيانات سرية.",
    "Public names go to PubChem as you type. Keep confidential queries offline.": "تُرسل الأسماء إلى PubChem أثناء الكتابة. لا ترسل بيانات سرية.",
    "Public names go to {0} as you type. Keep confidential queries offline.": "تُرسل الأسماء إلى {0} أثناء الكتابة. لا ترسل بيانات سرية.",
    "Name, UniProt accession or PDB ID": "اسم أو رقم UniProt أو رقم PDB",
    "All results": "كل النتائج",
    "Name, engine or type": "اسم أو محرك أو نوع",
    "None yet. Your finished simulations appear here.": "لا يوجد شيء بعد. تظهر هنا محاكاتك المنتهية.",
    "{0} folders could not be read. Their files are still there.": "لم تُقرأ {0} من المجلدات. ملفاتها ما زالت موجودة.",
    "Molecule in water": "جزيء في الماء",
    "Vibrations": "اهتزازات",
    "Infrared spectrum": "طيف الأشعة تحت الحمراء",
    "What do you want to simulate?": "ماذا تريد أن تحاكي؟",
    "A mixture of several liquids?": "خليط من عدة سوائل؟",
    "Build it on the first page": "ابنِه في الصفحة الأولى",
    "Reading the record and preparing it. This can take a minute.": "أقرأ السجل وأحضّره. قد يستغرق ذلك دقيقة.",
    "This record could not be opened": "تعذر فتح هذا السجل",
    "Find another record": "ابحث عن سجل آخر",
    "Energy and geometry in the workspace": "الطاقة والبنية في مساحة العمل",
    "Choose a file of at most {0} MB.": "اختر ملفاً لا يزيد على {0} ميغابايت.",
    "Predicted model, not an experiment": "نموذج متوقَّع وليس تجربة",
    "Calculated shape": "شكل محسوب",
    "Your file": "ملفك",
    "Structure of {0}": "بنية {0}",
    "Review": "راجع",
    "Surroundings": "الوسط المحيط",
    "Run": "شغّل",
    "Chosen": "اختيارات",
    "Assigned": "تعيينات",
    "Predicted": "توقعات",
    "Removed": "محذوف",
    "Added": "مضاف",
    "Kept": "باقٍ",
    "Your choice": "اختيارك",
    "{0} more": "{0} أخرى", "You can change": "يمكنك تغييرها", "About this choice": "عن هذا الاختيار", "Details": "التفاصيل", "Kept as it was: {0}": "بقي كما كان: {0}",
    "Solve this first": "حُلّ هذا أولاً",
    "Check this": "انتبه",
    "What to do": "الحل:",
    "Preparing again…": "أحضّر من جديد…",
    "That choice was not possible, so the former one is back.": "هذا الاختيار غير ممكن، فعاد الاختيار السابق.",
    "Water": "الماء",
    "TIP3P water": "ماء TIP3P",
    "SPC/E water": "ماء SPC/E",
    "SPC water": "ماء SPC",
    "No water (vacuum)": "دون ماء (فراغ)",
    "Salt, NaCl (mol/L)": "الملح NaCl (mol/L)",
    "Water around it (nm)": "الماء حوله (nm)",
    "Balance the charge": "معادلة الشحنة",
    "Ions need water.": "تحتاج الأيونات إلى ماء.",
    "The charge is 0. Nothing is added.": "الشحنة 0. لا يُضاف شيء.",
    "The charge is {0}. Chloride ions to add: {1}.": "الشحنة {0}. يُضاف {1} من أيونات الكلوريد.",
    "The charge is {0}. Sodium ions to add: {1}.": "الشحنة {0}. يُضاف {1} من أيونات الصوديوم.",
    "The charge stays {0}. A box with a net charge gives a wrong pressure and energy.": "تبقى الشحنة {0}. الصندوق المشحون يعطي ضغطاً وطاقة خاطئين.",
    "{0}: use a number from {1} to {2}.": "{0}: اكتب رقماً من {1} إلى {2}.",
    "Solve the red points of step 1 first.": "حُلّ النقاط الحمراء في الخطوة 1 أولاً.",
    "atoms": "ذرة",
    "One after the other": "الواحد بعد الآخر",
    "A rough guess for this computer.": "تقدير تقريبي لهذا الحاسوب.",
    "about {0} s": "نحو {0} ثانية",
    "about {0} min": "نحو {0} دقيقة",
    "about {0} h": "نحو {0} ساعة",
    "Study as text, {0} checks passed": "الدراسة كنص، نجح {0} من الفحوص",
    "Open in the editor": "افتح في المحرر",
    "Show the result": "اعرض النتيجة",
    "Back to the setup": "العودة إلى الإعداد",
    "Motion of the molecule": "حركة الجزيء",
    "Measured motion": "الحركة المقيسة",
    "RMSD from the start (nm)": "‏RMSD عن البداية (nm)",
    "Radius of gyration (nm)": "نصف قطر الدوران (nm)",
    "RMSD after the best superposition: Cα atoms of a protein, heavy atoms of another molecule. A curve that still rises needs a longer run.": "يُحسب RMSD بعد أفضل تطابق: ذرات Cα في البروتين والذرات الثقيلة في غيره. إذا كان المنحنى ما زال يرتفع فأطل مدة التشغيل.",
    "Starting structure without water": "البنية الابتدائية دون ماء",
    "Starting energies in numbers (kJ/mol)": "الطاقات الابتدائية بالأرقام (kJ/mol)",
    "Energy check passed: the starting energy of each engine agrees with an independent calculation.": "نجح فحص الطاقة: الطاقة الابتدائية لكل محرك تطابق حساباً مستقلاً.",
    "Energy check failed: an energy does not agree with the independent calculation. Do not use these results.": "فشل فحص الطاقة: إحدى الطاقات لا تطابق الحساب المستقل. لا تستعمل هذه النتائج.",
    "Energy check passed: at the start and in the last frame the energy of each engine agrees with an independent calculation.": "نجح فحص الطاقة: طاقة كل محرك في البداية وفي آخر إطار تطابق حساباً مستقلاً.",
    "The energy check in numbers (kJ/mol)": "فحص الطاقة بالأرقام (kJ/mol)", "last frame": "آخر إطار",
    "This file is too large for the workspace. Simulate can prepare it.": "هذا الملف أكبر من حد مساحة العمل. صفحة «حاكِ» تستطيع تهيئته.",
    "from {0} ps": "من {0} ps", "preparing": "التحضير",
    "Simulate this file": "حاكِ هذا الملف",
    "The empty place can close or change in the simulation. This is the protein alone, not the complex.": "قد ينغلق الموضع الفارغ أو يتغير أثناء المحاكاة. هذا هو البروتين وحده، لا المعقد.",
    "This is the protein alone, not the complex. Parts that touched the nucleic acid can move away.": "هذا هو البروتين وحده، لا المعقد. قد تبتعد الأجزاء التي كانت تلامس الحمض النووي.",
    "The packing inside the protein is then a model of this program, not the experiment. Take an entry with side chains, or the AlphaFold model.": "ترتيب داخل البروتين يصبح من صنع هذا البرنامج، لا من التجربة. خذ سجلاً فيه السلاسل الجانبية، أو نموذج AlphaFold.",
    "Drag to rotate, scroll to zoom.": "اسحب للتدوير ومرّر للتكبير.",
    "From a molecule to a result in five steps.": "من الجزيء إلى النتيجة في خمس خطوات.",
    "Find": "ابحث",
    "Type a name, a formula, a SMILES, a PDB ID or a UniProt number in the search field. You can also open your own file.": "اكتب في حقل البحث اسماً أو صيغة أو SMILES أو رقم PDB أو رقم UniProt. يمكنك أيضاً فتح ملف من عندك.",
    "Press Simulate": "اضغط حاكِ",
    "The button stands beside every compound, protein and structure.": "الزر موجود بجانب كل مركب وبروتين وبنية.",
    "You see what was removed, added or chosen, and why. Solve the red points first. Change what you do not agree with.": "ترى ما حُذف وما أُضيف وما اختير، مع السبب. حُلّ النقاط الحمراء أولاً، وغيّر ما لا توافق عليه.",
    "Choose the surroundings": "اختر الوسط المحيط",
    "Water, salt, temperature, time and engine. The values on the page are a usual start.": "الماء والملح ودرجة الحرارة والمدة والمحرك. القيم المكتوبة في الصفحة بداية معتادة.",
    "The page shows the time it will take, then the progress and the result. Every result stays in Results.": "تعرض الصفحة المدة المتوقعة ثم التقدم ثم النتيجة. تبقى كل نتيجة في صفحة النتائج.",
    "You know exactly what you want? Build a mixture on the first page, or write it in the Language editor under More.": "تعرف ما تريد بالضبط؟ ابنِ خليطاً في الصفحة الرئيسية، أو اكتبه في محرر اللغة ضمن المزيد.",
    "The workspace: structures, energies and spectra": "مساحة العمل: البنى والطاقات والأطياف",
    "Open Learn for five hands-on tasks with worked solutions. Choose AI disclosure on a completed result to describe help you used.": "افتح التعلّم لخمس مهام عملية مع حلولها. اختر الإفصاح عن الذكاء الاصطناعي في نتيجة مكتملة لتصف المساعدة التي استعملتها.",
    "In Compounds, start typing a name, formula or SMILES. Click a suggestion, use the arrows and Enter, or submit your own text. Clear Match complete name to search related names. Choose a record and check the CID, IUPAC name and stereochemistry. You can also import XYZ, MOL, SDF or PDB files.": "في المركبات اكتب اسماً أو صيغة أو SMILES، ثم اختر اقتراحاً أو اضغط Enter. أزل علامة مطابقة الاسم الكامل للبحث عن أسماء قريبة. اختر سجلاً وراجع CID واسم IUPAC والكيمياء الفراغية. يمكنك أيضاً استيراد ملفات XYZ أو MOL أو SDF أو PDB.",
    "Drag or use arrow keys to rotate. Select two atoms to measure a distance or three to measure an angle at the second atom. The 3D view shows connectivity. Use 2D for bond orders.": "اسحب أو استعمل الأسهم للتدوير. اختر ذرتين لقياس المسافة أو ثلاثاً لقياس الزاوية عند الذرة الثانية. يبيّن العرض ثلاثي الأبعاد الذرات المرتبطة، ويبيّن العرض 2D رتب الروابط.",
    "Choose an installed engine and check charge, singlet assumption, method and conditions. Studio supports small, neutral H/C/N/O/F molecules. A seeded conformer is a starting guess.": "اختر محركاً مثبتاً وراجع الشحنة والحالة الأحادية والطريقة والشروط. تدعم مساحة العمل جزيئات صغيرة متعادلة من H وC وN وO وF. الشكل المولّد من البذرة تخمين ابتدائي.",
    "Projects groups molecules, notes and results in your output folder. Results reopens saved calculations. Rotation only changes your view. Edit atom creates a separate coordinate copy. Save XYZ uses nm.": "تجمع المشاريع الجزيئات والملاحظات والنتائج في مجلدك. تعيد صفحة النتائج فتح الحسابات المحفوظة. التدوير يغيّر العرض فقط. ينشئ تعديل الذرة نسخة منفصلة. يستعمل حفظ XYZ وحدة nm.",
    "Check structures and mmCIF availability": "راجع البنى وتوفر ملفات mmCIF",
    "Source entry": "السجل الأصلي",
    "UniProtKB entry": "سجل UniProtKB",
    "The entry differs from the search result. Review UniProt before continuing.": "يختلف السجل عن نتيجة البحث. راجع UniProt قبل المتابعة.",
    "The selected peptide annotation changed. Review the current UniProt entry.": "تغيّر وصف الببتيد المختار. راجع سجل UniProt الحالي.",
    "Canonical sequence · {0} aa": "التسلسل الأساسي · {0} aa",
    "AlphaFold DB prediction · {0}": "توقّع AlphaFold DB · {0}",
    "{0} · uncertain boundaries. No fragment extracted.": "{0} · الحدود غير مؤكدة. لم تُستخرج أي قطعة.",
    "e.g. caffeine": "مثال: caffeine",
    "e.g. C2H6O": "مثال: C2H6O",
    "e.g. insulin or P01308": "مثال: insulin أو P01308",
    "e.g. oxytocin": "مثال: oxytocin",
    "e.g. ubiquitin or 1UBQ": "مثال: ubiquitin أو 1UBQ",
    // What the preparation of a molecule says
    "Plan for many nanoseconds and several seeds.": "خطّط لنانوثوانٍ كثيرة ولعدة بذور.",
    "Protein chains": "سلاسل البروتين",
    "The default is the biological unit that the authors describe, if this file has it.": "القيمة الأولى هي الوحدة الحيوية التي يصفها أصحاب البنية، إن كانت في الملف.",
    "Sets which acids and bases carry a proton, from the usual pKa of each amino acid. No pKa is calculated for this structure, and no side chain is flipped.": "يحدد أي الأحماض والقواعد تحمل بروتوناً، حسب pKa المعتاد لكل حمض أميني. لا يُحسب pKa لهذه البنية ولا تُقلب أي سلسلة جانبية.",
    "Build missing side chain atoms": "ابنِ ذرات السلاسل الجانبية الناقصة",
    "Adds the side chain atoms that were not seen in the experiment. Loops are not built.": "يضيف ذرات السلاسل الجانبية التي لم تُرصد في التجربة. لا تُبنى الحلقات الناقصة.",
    "The file holds several models of the same molecule. One of them is simulated.": "في الملف عدة نماذج للجزيء نفسه. يُحاكى واحد منها.",
    "Alternate positions": "المواضع البديلة",
    "Some atoms were seen at several places. Every residue takes one of them.": "رُصدت بعض الذرات في أكثر من موضع. تأخذ كل بقية موضعاً واحداً.",
    "The most occupied one of each residue": "الأكثر إشغالاً في كل بقية",
    "Replace modified residues": "استبدل البقايا المعدّلة",
    "ff14SB describes the usual amino acids only. A modified residue can be replaced by the one that it was made from.": "يصف ff14SB الأحماض الأمينية المعتادة فقط. يمكن استبدال البقية المعدّلة بالحمض الذي صُنعت منه.",
    "Disulfide bonds": "الجسور الكبريتية",
    "Found from the records of the file and from sulfur atoms within 0.25 nm.": "من سجلات الملف ومن ذرات الكبريت التي تقل المسافة بينها عن 0.25 nm.",
    "proton on ND1": "البروتون على ND1",
    "proton on NE2": "البروتون على NE2",
    "protons on both nitrogens, charge +1": "بروتون على كل من النتروجينين، الشحنة +1",
    "neutral aspartic acid": "حمض أسبارتيك متعادل",
    "neutral glutamic acid": "حمض غلوتاميك متعادل",
    "neutral lysine": "ليسين متعادل",
    "negative cysteine": "سيستئين سالب",
    "New water is added around the protein. Waters inside it start empty.": "يُضاف ماء جديد حول البروتين. تبدأ مواضع الماء داخله فارغة.",
    "Placed by OpenMM for the chosen pH and relaxed with ff14SB, while the other atoms stayed in place.": "وضعها OpenMM حسب pH المختار ثم أرخاها مع ff14SB، وبقيت الذرات الأخرى في مكانها.",
    "The entry has no residues before or after.": "لا توجد في السجل بقايا قبلها أو بعدها.",
    "The real chain continues.": "السلسلة الحقيقية أطول من ذلك.",
    "The file does not say whether the real chain continues.": "لا يذكر الملف هل السلسلة الحقيقية أطول.",
    "One model is one starting structure. The others are left out.": "النموذج الواحد بنية ابتدائية واحدة. تُترك النماذج الأخرى.",
    "It is not among the kept chains.": "ليست من السلاسل المختارة.",
    "An atom can only be at one place when the simulation starts.": "لا تكون الذرة إلا في موضع واحد عند بدء المحاكاة.",
    "Both cysteines get a hydrogen on their sulfur.": "يأخذ كبريت كل من السيستئينين ذرة هيدروجين.",
    "the shape of a predicted model": "شكل نموذج متوقَّع",
    "It was computed from the sequence and never measured.": "حُسب من التسلسل ولم يُقس قط.",
    "The file names no chains. Each part that ends with a TER line got a letter.": "لا يسمي الملف السلاسل. أُعطي حرف لكل جزء ينتهي بسطر TER.",
    "Results that depend on contacts between the copies need the whole assembly. Files with symmetric copies cannot be prepared yet.": "النتائج التي تعتمد على التلامس بين النسخ تحتاج إلى التجمع الكامل. لا يمكن تحضير النسخ المتناظرة بعد.",
    "Their start is a guess. Side chains find their place in the simulation, a backbone may not.": "بدايتها تخمين. تجد السلاسل الجانبية مكانها أثناء المحاكاة، وقد لا يجده الهيكل.",
    "Loops and backbones cannot be built yet. Take another entry of this protein, or its predicted model from the AlphaFold DB.": "لا يمكن بناء الحلقات والهيكل الناقص بعد. استعمل سجلاً آخر لهذا البروتين أو نموذجه المتوقَّع من AlphaFold.",
    "The new end is charged, which the real chain is not at this place. Do not interpret results next to it.": "النهاية الجديدة مشحونة، والسلسلة الحقيقية ليست كذلك هنا. لا تفسّر النتائج القريبة منها.",
    "Compare with measured or calculated pKa values of this protein.": "قارن بقيم pKa مقيسة أو محسوبة لهذا البروتين.",
    "Look for measured pKa values. To add a proton, name one residue ASH (for ASP) or GLH (for GLU) in a copy of the file.": "ابحث عن قيم pKa مقيسة. لإضافة بروتون سمِّ إحدى البقيتين ASH (بدل ASP) أو GLH (بدل GLU) في نسخة من الملف.",
    "Compare with the paper of this structure. To use the form of the file, write it as the residue name in a copy of the file.": "قارن بالبحث المنشور عن هذه البنية. لاستعمال شكل الملف اكتبه اسماً للبقية في نسخة من الملف.",
    "This file has no protein chain, only nucleic acids. They cannot be prepared yet. Choose an entry with a protein.": "لا توجد في هذا الملف سلسلة بروتين، بل أحماض نووية فقط، ولا يمكن تحضيرها بعد. اختر سجلاً فيه بروتين.",
    "Turn on 'Build missing side chain atoms'. ff14SB needs every atom.": "فعّل بناء ذرات السلاسل الجانبية الناقصة. يحتاج ff14SB إلى كل الذرات.",
    "Choose chains without it, or another entry of this protein.": "اختر سلاسل لا تحتويها، أو سجلاً آخر لهذا البروتين.",
    "Keep both chains to keep this disulfide.": "أبقِ السلسلتين معاً لتبقي هذا الجسر.",
    "Such regions are often flexible or wrong. Do not interpret their shape.": "كثيراً ما تكون هذه المناطق مرنة أو خاطئة. لا تفسّر شكلها.",
    "Minimize the energy before the first stage and look at these residues.": "خفّض الطاقة قبل المرحلة الأولى وانظر إلى هذه البقايا.",
    "Correct the file, or choose another conformer or model.": "صحّح الملف، أو اختر موضعاً بديلاً أو نموذجاً آخر.",
    "Do not trust results near this site. Its shape and its protons depend on the ion. Proteins with metal ions cannot be prepared yet.": "لا تثق بالنتائج قرب هذا الموقع، فشكله وبروتوناته تعتمد على الأيون. لا يمكن تحضير البروتينات مع أيونات الفلزات بعد.",
    "The amino acid is simulated in its plain form. Do not trust results near this place if the group matters there.": "يُحاكى الحمض الأميني بشكله العادي. لا تثق بالنتائج القريبة إذا كانت المجموعة مهمة هناك.",
    "Keep fewer chains.": "أبقِ سلاسل أقل.",
    "Look at these residues. Another conformer may have the bond.": "انظر إلى هاتين البقيتين. قد يحتوي موضع بديل على الرابطة.",
    "Protonation": "البرتنة",
    "As given": "كما في السجل",
    "as given": "كما في السجل",
    "pH 7 (simple rules)": "‏pH 7 (قواعد بسيطة)",
    "The rules use textbook pKa values of common groups: carboxylic, sulfonic and phosphoric acids, tetrazoles, acyl sulfonamides, aliphatic amines, guanidines and amidines. They are no pKa calculation for this molecule.": "تستعمل القواعد قيم pKa المعروفة للمجموعات الشائعة مثل الأحماض الكربوكسيلية والأمينات. هي ليست حساباً لقيمة pKa في هذا الجزيء.",
    "Force field": "حقل القوى",
    "OpenFF versions that are installed here. Use one version for all studies that you compare.": "نسخ OpenFF المثبتة هنا. استعمل نسخة واحدة لكل الدراسات التي تقارنها.",
    "AM1-BCC, made for OpenFF": "‏AM1-BCC، الأنسب",
    "Gasteiger, at once": "‏Gasteiger، فوراً",
    "OpenFF was fitted with AM1-BCC charges. They need AmberTools, which exists for Linux only. Gasteiger charges work everywhere and are good for a first try.": "ضُبط OpenFF مع شحنات AM1-BCC. تحتاج إلى AmberTools المتاح على Linux فقط. تعمل شحنات Gasteiger في كل مكان وتصلح لتجربة أولى.",
    "Components": "المكونات",
    "The record holds several separate parts. Water of a crystal is left out, because the box is filled with water anyway.": "في السجل عدة أجزاء منفصلة. يُترك ماء البلورة لأن الصندوق يُملأ بالماء على كل حال.",
    "Stereoisomer": "المصاوغ الفراغي",
    "not chosen yet": "لم يُختر بعد",
    "The record does not say which isomer it is. R and S follow the atoms of the SMILES. Two mirror images give the same energies, densities and speeds in water. Other isomers are different compounds.": "لا يذكر السجل أي مصاوغ هو. يتبع R وS ترتيب الذرات في SMILES. تعطي الصورتان المرآتيتان الطاقة والكثافة والسرعة نفسها في الماء. المصاوغات الأخرى مركبات مختلفة.",
    "Use natural masses": "استعمل الكتل الطبيعية",
    "the tested version of Kidepolku": "النسخة التي جُرّبت مع Kidepolku",
    "OpenFF was fitted with these charges": "ضُبط OpenFF مع هذه الشحنات",
    "the starting shape": "الشكل الابتدائي",
    "one conformer from RDKit (ETKDG). Minimization and the run change it": "شكل فراغي واحد من RDKit. يتغير أثناء خفض الطاقة والتشغيل",
    "the rules find nothing to change at pH 7": "لا تجد القواعد شيئاً لتغييره عند pH 7",
    "a separate part of the record": "جزء منفصل في السجل",
    "your choice": "اختيارك",
    "the usual form in neutral water": "الشكل المعتاد في الماء المتعادل",
    "the record defines it": "يحدده السجل",
    "the record leaves it open": "لا يحدده السجل",
    "not chosen": "غير مختار",
    "water of the crystal. In solution it is part of the water around the molecule": "ماء البلورة. في المحلول هو جزء من الماء حول الجزيء",
    "carboxylic acid": "حمض كربوكسيلي",
    "aliphatic amine": "أمين أليفاتي",
    "Set protonation to pH 7, or keep the given form if you study it on purpose.": "اختر pH 7 في البرتنة، أو أبقِ الشكل الحالي إذا كنت تدرسه عن قصد.",
    "Choose one in stereo. Nothing is chosen for you, because isomers can be different compounds.": "اختر واحداً في المصاوغ الفراغي. لا يُختار شيء بدلاً منك، لأن المصاوغات قد تكون مركبات مختلفة.",
    "Choose a compound without this metal. No route of Kidepolku has parameters for it at present. The program xtb (GFN2-xTB) covers metals up to radon and can be used by itself.": "اختر مركباً دون هذا الفلز. لا يملك Kidepolku معاملات له حالياً. برنامج xtb يغطي الفلزات حتى الرادون ويمكن استعماله وحده.",
    "Choose at least one of the components.": "اختر مكوناً واحداً على الأقل.",
    "No component is chosen.": "لم يُختر أي مكون.",
    "Check the structure, or choose another one.": "راجع البنية أو اختر غيرها.",
    "removed from": "مأخوذ من",
    "added to": "مضاف إلى",
    "before": "قبل",
    "after": "بعد",
    "platinum (Pt)": "البلاتين (Pt)",
  };
  // Sentences of the server that hold numbers and names. The parts are translated too.
  const sentences = [
    [/^The averages come from (\S+ \w+)\. This shows that the setup works\. It is no result about the protein\.$/, "المتوسطات من {0} فقط. هذا يبيّن أن الإعداد يعمل، وليس نتيجة عن البروتين."],
    [/^(\d+) waters?$/, "{0} جزيء ماء"],
    [/^(\d+) hydrogens?$/, "{0} ذرة هيدروجين"],
    [/^(\d+) hydrogen atoms?$/, "{0} ذرة هيدروجين"],
    [/^(\d+) deposited hydrogens?$/, "{0} ذرة هيدروجين من الملف"],
    [/^(\d+) atoms? with partial occupancy$/, "{0} ذرة إشغالها جزئي"],
    [/^(\d+) atoms? with zero occupancy$/, "{0} ذرة إشغالها صفر"],
    [/^(\d+) ligands?: (.+)$/, "عدد الروابط {0}: {1}"],
    [/^(\d+) ions?: (.+)$/, "عدد الأيونات {0}: {1}"],
    [/^chain (\S+) with (\d+) nucleotides?$/, "السلسلة {0}، {1} نكليوتيد"],
    [/^chain (\S+) with (\d+) residues?$/, "السلسلة {0}، {1} بقية"],
    [/^disulfide (.+)$/, "جسر كبريتي {0}"],
    [/^model (\d+) of (\d+)$/, "النموذج {0} من {1}"],
    [/^model (\d+)$/, "النموذج {0}"],
    [/^Conformer (\S+) where it exists$/, "الموضع {0} حيث يوجد"],
    [/^(.+): (proton on N\w\d|protons on both nitrogens, charge \+1|neutral aspartic acid|neutral glutamic acid|neutral lysine|negative cysteine)$/, "{0}: {1}"],
    [/^chain (\S+): (.+) starts with (NH[23]\+), (.+) ends with (COO-)$/, "السلسلة {0}: تبدأ {1} بـ {2} وتنتهي {3} بـ {4}"],
    [/^the second oxygen OXT of (.+)$/, "الأكسجين الثاني OXT في {0}"],
    [/^(\d+) (\S+) become (\S+)$/, "{0} {1} تصبح {2}"],
    [/^(\S+): (.+), (\d+) residues?$/, "{0}: {1}، {2} بقية"],
    [/^(\d+) atoms? of other conformers$/, "{0} ذرة من المواضع البديلة الأخرى"],
    [/^force field (\S+)$/, "حقل القوى {0}"],
    [/^(\S+) partial charges$/, "شحنات جزئية {0}"],
    [/^proton (removed from|added to) (\S+) of (\S+) \((.+)\)$/, "بروتون {0} {1} في {2} ({3})"],
    [/^the given protonation of (.+), no net charge$/, "برتنة {0} كما في السجل، الشحنة 0"],
    [/^the given protonation of (.+), charge (\S+) e$/, "برتنة {0} كما في السجل، الشحنة {1}"],
    [/^stereoisomer (\S+) of (.+)$/, "المصاوغ {0} من {1}"],
    [/^given stereo of (.+): (.+)$/, "الكيمياء الفراغية في {0}: {1}"],
    [/^typical pKa (.+)$/, "قيمة pKa المعتادة {0}"],
    [/^(\d+) to (\d+)$/, "{0} إلى {1}"],
    [/^(HI[DEP]|ASH|GLH|LYN|CYM)\. This is the usual form at (pH \S+?)\.$/, "{0}. هذا هو الشكل المعتاد عند {1}."],
    [/^(HI[DE])\. Neutral at (pH \S+)\. The proton goes to the nitrogen that finds a hydrogen bond, and to ND1 if neither does\.$/, "{0}. متعادل عند {1}. يذهب البروتون إلى النتروجين الذي يجد رابطة هيدروجينية، وإلا إلى ND1."],
    [/^The sulfur atoms are (\S+ nm) apart and SSBOND lists the bond\.$/, "المسافة بين ذرتي الكبريت {0}، والرابطة مذكورة في SSBOND."],
    [/^The sulfur atoms are (\S+ nm) apart\. SSBOND does not list it\.$/, "المسافة بين ذرتي الكبريت {0}. لا تذكرها SSBOND."],
    [/^Each is simulated as fully present\. (.+)$/, "تُحاكى كل منها كأنها موجودة بالكامل. {0}"],
    [/^All hydrogens are placed again for the chosen pH\. Removed: (.+)\.$/, "تُوضع كل ذرات الهيدروجين من جديد حسب pH المختار. حُذف: {0}"],
    [/^Only the protein is simulated yet\. Removed: (.+)\.$/, "يُحاكى البروتين وحده حالياً. حُذف: {0}"],
    [/^Nucleic acids cannot be simulated yet\. Removed: (.+)\.$/, "لا يمكن محاكاة الأحماض النووية بعد. حُذف: {0}"],
    [/^Chain (\S+) ends here as a carboxylate\.$/, "تنتهي السلسلة {0} هنا بمجموعة كربوكسيلات."],
    [/^Not in the file: (.+)\. They are placed without overlaps and relaxed\. Their real place is unknown\.$/, "غير موجودة في الملف: {0}. وُضعت دون تداخل ثم أُرخيت. موضعها الحقيقي غير معروف."],
    [/^Chain (\S+) has a gap between (.+) and (.+), (\d+) residues? not seen: (.+)\. C and N are (\S+ nm) apart\.$/, "في السلسلة {0} فجوة بين {1} و{2}. لم تُرصد {3} بقية: {4}. المسافة بين C وN هي {5}."],
    [/^(.+): ff14SB has no parameters for modified residues\.$/, "{0}: لا يملك ff14SB معاملات للبقايا المعدّلة."],
    [/^Turn on 'Replace modified residues' to simulate (.+) instead of (.+)\. If the modification matters for your question, use another force field\.$/, "فعّل استبدال البقايا المعدّلة لمحاكاة {0} بدل {1}. إذا كان التعديل مهماً لسؤالك فاستعمل حقل قوى آخر."],
    [/^The biological unit of this entry has (\d+) copies of chain (\S+), but this file has one\. The symmetric copies are missing\.$/, "في الوحدة الحيوية لهذا السجل {0} نسخ من السلسلة {1}، وفي هذا الملف نسخة واحدة. النسخ المتناظرة ناقصة."],
    [/^(\d+) atoms? have zero occupancy: the authors placed them without seeing them\. They belong to (.+)\.$/, "إشغال {0} ذرة هو صفر: وضعها أصحاب البنية دون أن يرصدوها. تعود إلى {1}."],
    [/^The real chain (\S+) has (\d+) residues? (before|after) (.+?) \((.+)\)\. They are not in the model\.$/, "في السلسلة الحقيقية {0} {1} بقية {2} {3} ({4}). ليست في النموذج."],
    [/^(pH \S+) is outside 6 to 8\. The forms at this pH come from the usual pKa of each amino acid\. Inside a protein the real pKa can differ by several units\.$/, "‏{0} خارج المجال 6 إلى 8. الأشكال عند هذه القيمة من pKa المعتاد لكل حمض أميني. داخل البروتين قد يختلف pKa الحقيقي بعدة وحدات."],
    [/^(.+) left the model\. The protein of the file has its shape with it\.$/, "أُزيل {0} من النموذج. شكل البروتين في الملف هو شكله معه."],
    [/^The nucleic acid of chains? (.+) was removed\. The protein of the file has its shape with it\.$/, "أُزيل الحمض النووي في السلسلة {0}. شكل البروتين في الملف هو شكله معه."],
    [/^(\d+) of (\d+) residues have no complete side chain in the file\. (\d+) atoms? are guesses\.$/, "{0} من {1} بقية بلا سلسلة جانبية كاملة في الملف. مواضع {2} ذرة تخمين."],
    [/^(.+) is bonded to (.+) in the file, (\S+) nm apart\. That residue was dropped, because its backbone is not complete\. .+ gets a hydrogen instead, and this disulfide is lost\.$/, "في الملف رابطة كبريت بين {0} و{1} بطول {2} nm. حُذفت البقية الثانية لأن هيكلها ناقص، فضاعت الرابطة وأخذت الأولى ذرة هيدروجين."],
    [/^Do not trust the shape near this residue\. Complete the backbone of (.+) in the file to keep the bond\.$/, "لا تثق بالشكل قرب هذه البقية. أكمل هيكل {0} في الملف لتبقى الرابطة."],
    [/^the last frame has (\S+) kJ\/mol on (\w+), but the independent energy is (\S+)\. The stages may follow another model than the study\. Do not use these results before you know why$/, "طاقة آخر إطار في {1} هي {0} kJ/mol، والحساب المستقل يعطي {2}. ربما اتبعت المراحل نموذجاً غير نموذج الدراسة. لا تستعمل هذه النتائج قبل معرفة السبب."],
    [/^Two negative acids touch each other, with oxygen atoms within 0\.32 nm: (.+)\. Such a pair often shares a proton, which no rule can see\.$/, "حمضان سالبان متلامسان، والمسافة بين ذرات الأكسجين أقل من 0.32 nm: {0}. كثيراً ما يتشارك مثلهما بروتوناً، ولا ترى ذلك أي قاعدة."],
    [/^The hydrogens of the file gave another form to (.+)\.$/, "ذرات الهيدروجين في الملف تعطي شكلاً آخر لـ {0}."],
    [/^Keep only chains? (.+), which (?:is|are) complete\.$/, "أبقِ السلاسل الكاملة فقط: {0}."],
    [/^This is a predicted model\. Its confidence pLDDT is below 70 in (\d+) residues?: (.+)\.$/, "هذا نموذج متوقَّع. درجة الثقة pLDDT أقل من 70 في {0} بقية: {1}."],
    [/^At pH 7 these groups usually have another charge: (.+)\.$/, "عند pH 7 تكون لهذه المجموعات شحنة أخرى عادةً: {0}."],
    [/^The record does not define the stereoisomer of (.+)\. (\d+) are possible\.$/, "لا يحدد السجل المصاوغ الفراغي لـ {0}. الممكن {1}."],
    [/^The record contains (.+): (.+)\. A metal can hold the pieces together as one complex, so nothing was taken apart\. OpenFF has no parameters for this metal\.$/, "في السجل {0}: {1}. قد يجمع الفلز الأجزاء في معقد واحد، لذلك لم تُفصل. لا يملك OpenFF معاملات لهذا الفلز."],
    [/^(.+), (.+ \(pKa .+\))$/, "{0}، {1}"],
    [/^(.+) \(pKa (.+)\)$/, "{0} (pKa {1})"],
    [/^AM1-BCC charges for (\d+) atoms are calculated when the study is checked\. That takes minutes on one core\.$/, "تُحسب شحنات AM1-BCC لعدد {0} ذرة عند فحص الدراسة. يستغرق ذلك دقائق على نواة واحدة."],
  ];
  const skip = "pre, code, textarea, script, style, svg.keep, .raw, #list .row, #suggestions, #name, #metadata";
  const english = new WeakMap();
  let current = "en";
  let watching = null;

  // A number with its unit is read from left to right, also in the middle of Arabic text.
  const units = /(^|[^\u2066\d.])([−-]?\d[\d.,]*\s(?:nm|ps|fs|K|bar|MPa|MB|kJ\/mol\/nm|kJ\/mol|g\/cm³))(?![\w/])/g;
  const tidy = (text) => text.replace(units, "$1\u2066$2\u2069");

  function t(text, ...values) {
    const found = (current === "ar" && ar[text]) || text;
    const whole = found.replace(/\{(\d)\}/g, (_, i) => values[i]);
    return found === text ? whole : tidy(whole);
  }

  // A name or number inside an Arabic sentence, or an Arabic word inside a list of names.
  const apart = (text) => (/[\u0600-\u06ff]/.test(text) ? "\u2067" : "\u2066") + text + "\u2069";

  // A sentence of the server, with its numbers and names put into the Arabic one.
  function say(text) {
    if (current !== "ar") return text;
    if (Object.hasOwn(ar, text)) return tidy(ar[text]);
    for (const [pattern, words] of sentences) {
      const found = text.match(pattern);
      if (found) return words.replace(/\{(\d)\}/g, (_, i) => apart(say(found[Number(i) + 1] ?? "")));
    }
    return text;
  }

  // The same as an element. What has no translation stays English and left to right.
  function told(tag, text, cls = "") {
    const words = say(text), item = node(tag, words, cls);
    if (current === "ar" && words === text) {
      item.classList.add("raw");
      item.dir = "ltr";
    }
    return item;
  }

  function swap(text) {
    const inner = text.trim();
    const found = Object.hasOwn(ar, inner) ? ar[inner] : null;
    return found === null || found.includes("{") ? null : text.replace(inner, () => tidy(found));
  }

  function each(root, fn) {
    if (root.nodeType === Node.TEXT_NODE) {
      if (!root.parentElement?.closest(skip)) fn(root, null);
      return;
    }
    if (root.nodeType !== Node.ELEMENT_NODE) return;
    const walk = document.createTreeWalker(root, NodeFilter.SHOW_TEXT | NodeFilter.SHOW_ELEMENT);
    for (let n = root; n; n = walk.nextNode()) {
      if (n.nodeType === Node.TEXT_NODE) {
        if (!n.parentElement?.closest(skip)) fn(n, null);
      } else
        for (const name of ["title", "aria-label", "placeholder", "label"])
          if (n.hasAttribute?.(name)) fn(n, name);
    }
  }

  function change(item, name) {
    const text = name ? item.getAttribute(name) : item.data;
    const next = swap(text);
    if (next === null || next === text) return;
    const kept = english.get(item) || {};
    kept[name || "text"] = text;
    english.set(item, kept);
    if (name) item.setAttribute(name, next);
    else item.data = next;
  }

  function restore(item, name) {
    const kept = english.get(item)?.[name || "text"];
    if (kept === undefined) return;
    if (name) item.setAttribute(name, kept);
    else item.data = kept;
    delete english.get(item)[name || "text"];
  }

  function set(lang, save = true) {
    if (lang === current) return;
    current = lang;
    const arabic = lang === "ar";
    document.documentElement.lang = lang;
    document.documentElement.dir = arabic ? "rtl" : "ltr";
    watching?.disconnect();
    watching = null;
    each(document.body, arabic ? change : restore);
    if (arabic) {
      watching = new MutationObserver((records) => {
        for (const r of records) {
          if (r.type === "childList") r.addedNodes.forEach((n) => each(n, change));
          else if (r.type === "characterData") each(r.target, change);
          else change(r.target, r.attributeName);
        }
      });
      watching.observe(document.body, { subtree: true, childList: true, characterData: true,
        attributes: true, attributeFilter: ["title", "aria-label", "placeholder", "label"] });
    }
    const button = document.getElementById("speech");
    button.textContent = arabic ? "English" : "العربية";
    button.lang = arabic ? "en" : "ar";
    if (save) try { localStorage.setItem(key, lang); } catch { /* The choice lasts for this page. */ }
    if (typeof StudioLanguage !== "undefined") StudioLanguage.redraw();
    if (typeof StudioToolbox !== "undefined") StudioToolbox.redraw();
    if (typeof StudioHome !== "undefined") StudioHome.redraw();
    if (typeof StudioDatabases !== "undefined") StudioDatabases.redraw();
    if (typeof StudioResults !== "undefined") StudioResults.redraw();
    if (typeof StudioSimulate !== "undefined") StudioSimulate.redraw();
  }

  function init() {
    document.getElementById("speech").onclick = () => set(current === "ar" ? "en" : "ar");
    let kept = null;
    try { kept = localStorage.getItem(key); } catch { /* English stays. */ }
    if (kept === "ar") set("ar", false);
  }
  return { t, say, told, set, init, lang: () => current, size: Object.keys(ar).length };
})();
