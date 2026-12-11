# Остаточний аудит GO / Reactome — recount3 (06.11.2026)

## Перевірка

- У ZIP є 5 × 2 таблиці всіх перевірених термінів і 5 × 2 таблиці з BH-FDR < 0.05. Для **кожної** категорії програма перерахувала рядки, перевірила `p.adjust < 0.05` і тотожність відфільтрованих записів повним таблицям. Помилок немає.
- Узгоджено п’ять розмірів генних множин із B: LRT 3157, Time priority 2341, кластери Lower 2019, ModerateHigher 1993, StrongHigher 299; сума кластерів = 4311, їхній LRT-перетин = 3157, часовий пріоритет = 2341.
- Використано GO Biological Process і ReactomePA, гіпергеометричну ORA із BH-корекцією, унікальні зіставлення Ensembl→Entrez; тло — експресовані/тестовані гени, доступні у відповідній анотації. Пакети R зафіксовано в `R_sessionInfo_GO_Reactome.txt`.
- Кількості нижче — **кількість термінів**, а не кількість генів; корельовані й вкладені GO-терміни не є незалежними біологічними відкриттями.

| set                    |   input_genes |   mapped_ENTREZ |   GO_BP_FDR05 |   Reactome_FDR05 |
|:-----------------------|--------------:|----------------:|--------------:|-----------------:|
| LRT_FDR05              |          3157 |            2795 |           762 |               83 |
| Time_priority          |          2341 |            1852 |           612 |               43 |
| Cluster_Lower          |          2019 |            1699 |           480 |              128 |
| Cluster_ModerateHigher |          1993 |            1638 |           233 |               10 |
| Cluster_StrongHigher   |           299 |             251 |            38 |                2 |

## Функціональна інтерпретація

Кластер **Lower** має найпереконливіші узгоджені категорії DNA replication, nuclear division, cell-cycle checkpoints, homologous recombination. Це функціональна характеристика списку знижено експресованих генів, **не пряме доведення сповільнення поділу клітин**.

Кластер **ModerateHigher** найсильніше характеризують actin filament organization, angiogenesis, kinase and interleukin signaling. Деякі значущі GO-терміни стосуються lipid localization/transport, однак називати весь кластер «ліпідно-метаболічним» було б некоректно.

Кластер **StrongHigher** має significant corticosteroid response and keratinocyte differentiation GO, а Reactome — Keratinization / Formation of cornified envelope. Через невеликий розмір кластеру та неспецифічні категорії це слід трактувати обережно, не як підтвердження тканинної диференціації A549.

Кількісні результати ORA **не є доказом** активації/пригнічення шляхів, причинних механізмів або фармакогеномних відмінностей пацієнтів. Найкраще формулювання: *over-representation of annotated genes*, із уточненням напрямку експресії за кластером.

## Деякі контрольні терміни

| Набір | Ресурс | Термін | BH-FDR |
|---|---|---|---:|
| Cluster_Lower | GO_BP | DNA replication | 8.9e-27 |
| Cluster_Lower | Reactome | Cell Cycle Checkpoints | 3.24e-13 |
| Cluster_Lower | Reactome | HDR through Homologous Recombination (HRR) | 5.7e-12 |
| Cluster_ModerateHigher | GO_BP | actin filament organization | 1.49e-05 |
| Cluster_ModerateHigher | GO_BP | angiogenesis | 6.69e-05 |
| Cluster_ModerateHigher | Reactome | Signaling by Interleukins | 0.0355 |
| Cluster_StrongHigher | GO_BP | response to corticosteroid | 0.00197 |
| Cluster_StrongHigher | Reactome | Keratinization | 0.00395 |
| Cluster_ModerateHigher | GO_BP | lipid localization | 0.00157 |

## Методологічні обмеження (не приховувати у дипломній)

1. Підрахунки recount3 отримані з покриття та масштабування за AUC; вони не є незалежними read/fragment-level counts. Тому DESeq2-FDR і pathway FDR мають пошуковий статус; пряма FASTQ-квантифікація з Salmon/featureCounts лишається зовнішньою валідацією.
2. Два біологічні повтори на часову комбінацію обмежують статистичну потужність.
3. Дизайн GSE104714 не містить генотипів донорів — novel GC-response-eQTL не розраховуються.
4. Множинність перевірок контролювалася BH для кожної ORA-множини, а не для всієї сукупності 5 генних множин × 2 бази. Множини перекриваються.
5. Ensembl-to-Entrez мапування відсікає неоднозначні ідентифікатори, тож функціонально-анотоване тло менше ніж 25074 генів, відмінне для GO та Reactome.

**Підсумок:** запланований пошуковий практичний аналіз A/B/C включно з оновленими функціональними результатами завершено й перевірено. Це не еквівалент усіх можливих валідацій.
