# Перенос изменений без потери истории

В архиве CFDToolkit_exam_fixes.zip есть весь рабочий проект, папка .git,
ветка exam-fixes и исходная exam-preparation. Сырые промежуточные расчёты
results/raw/ исключены согласно .gitignore; итоговые CSV, графики и
четыре PDF-отчёта включены.

Вариант с отдельным Git bundle: в уже существующем клоне проекта

```bash
git status
git fetch /path/to/CFDToolkit_exam_fixes.bundle exam-fixes:refs/heads/exam-fixes-review
git log --oneline --graph --all
git diff --stat HEAD..exam-fixes-review
```

Если ваш текущий HEAD является предком новой ветки, можно выполнить
`git merge --ff-only exam-fixes-review` на нужной ветке. Если история
разошлась, сначала проверьте различия и подготовьте обычный merge/PR;
не используйте принудительный push. Исходная база исправлений — 52757bd.
Ранние коммиты подготовки экзамена также присутствуют в bundle.

Отдельные исправления видны командой
`git log --oneline 52757bd..exam-fixes-review`.
Фактическая проверка GitHub/автопроверки преподавателя требует после
согласования изменений отправить выбранную ветку в ваш репозиторий.
Ни одна ветка на GitHub из этой среды не изменялась.
