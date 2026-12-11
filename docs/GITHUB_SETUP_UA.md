# Публікація репозиторію на GitHub — покроково

## 1. Підготовка

Розпакуйте ZIP локально. Перед публікацією перегляньте `docs/DATA_PROVENANCE.md`, `docs/RESEARCH_SCOPE.md`, наявні таблиці та умови доступу до вихідних даних. **Не публікуйте** індивідуальні GDU-генотипи, локальні VCF/GDS/RDS, токени та файли, на які немає дозволу. За потреби замініть назву організації, текст установи та ім'я в `CITATION.cff` після авторської перевірки.

## 2. Перевірка локального набору

```bash
python scripts/validation/verify_release.py
python -m unittest discover -s tests -v
```

Ці команди перевіряють **узгодженість опублікованих результатів**, не виконують RNA-seq та генотипування заново.

## 3. Створіть порожній репозиторій

На GitHub: **New repository** → бажана назва, наприклад `glucocorticoid-response-genomics` → виберіть доступ → **Create repository**. Не створюйте окремий README, оскільки він уже є. До першого публічного релізу перевірте, чи можна розповсюджувати всі включені похідні таблиці й суплементи. Почати можна з приватного репозиторію.

## 4. Залийте локально підготовлені файли

```bash
cd glucocorticoid-response-research
git init
git add .
git commit -m "Initial research archive: genomic, transcriptomic and integration analyses"
git branch -M main
git remote add origin https://github.com/YOUR_USERNAME/YOUR_REPOSITORY.git
git push -u origin main
```

Заміни `YOUR_USERNAME` та `YOUR_REPOSITORY` власними значеннями. GitHub може запросити авторизацію в браузері або через GitHub CLI. ZIP треба **розпакувати** перед `git add`.

## 5. Фіналізація

- Додайте правдивий опис проєкту та теми дослідження.
- Виберіть ліцензію **свідомо** лише після перевірки прав на код і дані; наразі в репозиторії немає `LICENSE`.
- Перевірте GitHub Actions → `Validate reported results`; це перевірка таблиць, не запуск усіх аналізів.
- Додайте авторизований DOI через Zenodo лише після фіналізації незмінного публічного релізу, якщо це потрібно.
- Використайте GitHub Release (наприклад `v1.0.0`) після перевірки відсутності приватних файлів і підтвердження відтворюваності.
