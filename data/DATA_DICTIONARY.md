# Data dictionary

Both files are comma-separated text with a header row. They contain the riboflavin data of Bühlmann, Kalisch and Meier (2014), "High-dimensional statistics with a view toward applications in biology", Annual Review of Statistics and Its Application 1, 255-278, from [the supplement of that article](https://www.annualreviews.org/content/journals/10.1146/annurev-statistics-022513-115545#supplementary_data). The data concern riboflavin (vitamin B2) production by *Bacillus subtilis*. There are 71 samples and 4088 genes, and no missing values.

## `riboflavin.csv`

One row per variable and one column per sample: 4089 rows and 72 columns.

| Column | Type | Meaning |
|---|---|---|
| first column (no name) | text | name of the variable: `q_RIBFLV` in the first row, then the gene names, such as `AADK_at` |
| other 71 columns, such as `b_Fbat107PT24.CEL` | number | values for one sample. The column name identifies the sample. |

| Row | Meaning |
|---|---|
| `q_RIBFLV` | logarithm of the riboflavin production rate, the response in the original study. Our experiments do not use it. |
| all other rows | logarithm of the expression level of one gene |

## `riboflavin_normalized.csv`

One row per sample and one column per gene: 71 rows and 4088 columns. This is the design matrix in `riboflavin_experiment.R`, where the responses are simulated.

| Column | Type | Meaning |
|---|---|---|
| `V1` to `V4088` | number | expression level of one gene. `Vj` is the gene in data row `j` + 1 of `riboflavin.csv`, so `V1` is `AADK_at`. The values are those of `riboflavin.csv`, centred to mean 0 and divided by its standard deviation (with divisor 71), so without a unit |
