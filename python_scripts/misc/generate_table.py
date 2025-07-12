###################################
def generate_publication_table(
    dataframe,
    columns=None,
    sections=None,
    table_caption="",
    table_label="tab:summary"
):
    """
    Generate a LaTeX (Overleaf-ready) publication-grade summary table for categorical and continuous variables.

    Args:
        dataframe (pd.DataFrame): The main dataframe containing all data.
        columns (dict or None): Optional. Keys are group labels (column headers), values are boolean masks (same length as dataframe) or functions that return a boolean mask.
            Example: {'Group 1': df['group']==1, 'Group 2': df['group']==2}
            If None, only a 'Total' column is shown.
        sections (dict): Keys are section headers (str). Values are either:
            - str: Name of a continuous variable column (mean ± SD will be shown).
            - dict: For categorical variables, keys are values in the data, values are display labels.
                Example: {'sex_v2': {1: 'Male', 2: 'Female'}}
        table_caption (str): Caption for the LaTeX table.
        table_label (str): Label for referencing the table in LaTeX.

    Returns:
        str: LaTeX code for the table.

    # Example usage:
    sections = {
        "Demographics": {"sex_v2": {1: "Male", 2: "Female"}},
        "Age": "age_v2",
        "Diagnosis": {"psychosis": {0: "No", 1: "Yes"}}
    }
    columns = {
        "SP Users": df["psycheduse_yn"] == "Yes",
        "Non-SP Users": df["psycheduse_yn"] != "Yes"
    }
    latex_code = generate_publication_table(df, columns=columns, sections=sections, table_caption="Sample Table", table_label="tab:sample")
    print(latex_code)
    """
    # Prepare columns
    if columns is None:
        columns = {"Total": pd.Series([True]*len(dataframe), index=dataframe.index)}
    else:
        # Ensure all masks are Series
        for k, v in columns.items():
            if callable(v):
                columns[k] = v(dataframe)
            elif not isinstance(v, pd.Series):
                columns[k] = pd.Series(v, index=dataframe.index)
        columns["Total"] = pd.Series([True]*len(dataframe), index=dataframe.index)

    col_labels = list(columns.keys())
    n_cols = len(col_labels)

    # Start LaTeX table
    latex = []
    latex.append("\\begin{table}[ht]")
    latex.append("\\centering")
    latex.append("\\caption{" + table_caption + "}")
    latex.append("\\label{" + table_label + "}")
    latex.append("\\begin{tabular}{l" + "c"*n_cols + "}")
    latex.append("\\hline")
    # Header row
    header = ["\\textbf{}"] + [f"\\textbf{{{col}}}" for col in col_labels]
    latex.append(" & ".join(header) + " \\\\")
    latex.append("\\hline")

    for section, var in sections.items():
        # Section header
        latex.append(f"\\textit{{{section}}} " + " & " * n_cols + "\\\\")
        if isinstance(var, str):
            # Continuous variable: mean ± SD on same row as section header
            row = [""]
            for col in col_labels:
                mask = columns[col]
                vals = dataframe.loc[mask, var].dropna()
                if len(vals) == 0:
                    cell = "--"
                else:
                    m = vals.mean()
                    s = vals.std()
                    cell = f"{m:.2f} $\\pm$ {s:.2f}"
                row.append(cell)
            latex.append(" & ".join(row) + " \\\\")
        elif isinstance(var, dict):
            # Categorical: section header is its own row, then each level
            # var is like {'race_v2': {1: 'Mouse', 2: 'Rat'}}
            colname = list(var.keys())[0]
            mapping = var[colname]
            for code, label in mapping.items():
                row = [label]
                for col in col_labels:
                    mask = columns[col]
                    vals = dataframe.loc[mask, colname]
                    n = (vals == code).sum()
                    total = mask.sum()
                    pct = (n / total * 100) if total > 0 else 0
                    if total == 0:
                        cell = "--"
                    else:
                        cell = f"{n} ({pct:.1f}\\%)"
                    row.append(cell)
                latex.append(" & ".join(row) + " \\\\")
        latex.append("\\hline")

    latex.append("\\end{tabular}")
    latex.append("\\end{table}")

    return "\n".join(latex)
