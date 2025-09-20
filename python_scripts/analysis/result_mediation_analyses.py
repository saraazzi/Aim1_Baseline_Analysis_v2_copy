#### Plot two effect_typess as separate rows -- INCLUDE NAN DVS
def results_mediation_analyses(thisdf, effect_types, dvtypes, savepath, showme=None, saveit=None, rpw_mark=True,label_dict=True):
    """
    Plot a grid of results: rows = effect_typess, columns = dvtype categories.
    Each panel shows the posterior probabilities and beta CIs for that effect_types x dvtype.

    Args:
        thisdf (pd.DataFrame): tidy results DF with columns:
            ['var','dv','prob_above_0','prob_below_0','Estimate','l-95% CI','u-95% CI','color','high_arrow','low_arrow','rpw']
        effect_types (str | list[str]): one effect_types or a list of effect_typess to plot as rows.
        dvtypes (str | list[str]): one dvtype or list of dvtypes (keys in dv_dict with suffix "_list") to plot as columns.
        savepath (str): Path with figure name (but not the .svg)
        showme (bool | None): show figure if True.
        saveit (bool | None): save figure if True.
        rpw_mark (bool): dashed outline for bars where rpw == 0.
        label_dict: dictionary with all possible DVs and the labels to geffect_typese each

    Returns:
        dict | tuple: dict[(this_effect_types, dvtype)] -> (plotting_data, x_positions, xlabs, panel_df).
                      If single effect_types and single dvtype, returns that tuple.
    """
    if label_dict==True:
        if "dv_to_lab" not in globals():
            sys.path.append('/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/python_scripts/modules')
            from dv_to_lab_dict_full import dv_to_lab
            label_dict = dv_to_lab
        else:
            label_dict = globals()["dv_to_lab"]

    # ---- Actual Function Begins ------- #
    # Normalize dvtypes to a list (columns)
    if isinstance(dvtypes, str):
        dvtype_list = [dvtypes]
    else:
        dvtype_list = list(dvtypes) if dvtypes is not None else []
    if len(dvtype_list) == 0:
        raise ValueError("dvtypes must be a non-empty string or list of strings")

    # Normalize effect_types(s) to a list (rows)
    if isinstance(effect_types, str):
        effect_types_list = [effect_types]
    else:
        effect_types_list = list(effect_types) if effect_types is not None else []
    if len(effect_types_list) == 0:
        raise ValueError("effect_types must be a non-empty string or list of strings")

    # Access dv_dict from the environment
    cat_map = globals().get('dv_dict', None)
    if not isinstance(cat_map, dict):
        msg = "Global 'dv_dict' not found or not a dict; define dv_dict before plotting."
        import warnings as _warn
        _warn.warn(msg)
        print(msg)
        return None

    def _get_betamax(df):
        if 'betamax' in globals():
            return globals()['betamax']
        vals = np.nan_to_num(df[['l-95% CI','u-95% CI','Estimate']].values, nan=0.0)
        return float(max(1.0, np.nanmax(np.abs(vals))))

    # Pretty labels for effect_typess
    effect_types_label_map = {
        'psycheduse_month_nomic': 'Past Month SP Uses',
        'psycheduse_6month_nomic': 'Past 6 Month SP Uses',
        'psycheduse_year_nomic': 'Past Year SP Uses',
        'psycheduse_life_nomic': 'Lifetime SP Uses',
        'psych_dayslastuse_nomicro': 'Days Since Last SP (No Micro)',
        'life_exposure_nomic': 'Life SP Exposure (Dose)'
    }

    nrows = len(effect_types_list)
    ncols = len(dvtype_list)
    fig_w = max(7 * ncols, 12)
    fig_h = max(4.5 * nrows, 6)
    fig, axes = plt.subplots(nrows, ncols, figsize=(fig_w, fig_h), squeeze=False)
    results_by_panel = {}
    
    for r, this_effect_types in enumerate(effect_types_list):
        for c, dv_cat in enumerate(dvtype_list):
            ax = axes[r, c]

            # Resolve DVs for this category
            dvs = []
            key = f"{dv_cat}_list"
            if key in cat_map and isinstance(cat_map[key], (list, tuple)):
                dvs = list(cat_map[key])

            # Build panel DF AND keep missing DVs by merging with a template
            thisdf = thisdf.copy()
            thisdf['dv'] = thisdf['dv'].astype(str)
            thisdf['var'] = thisdf['var'].astype(str)
            raw_panel = thisdf[(thisdf['var'] == this_effect_types) & (thisdf['dv'].isin(dvs))].copy()
            template = pd.DataFrame({'dv': pd.Series(dvs,dtype=object)})
            panel_df = template.merge(raw_panel, on='dv', how='left')

            # try:
            #     panel_df = template.merge(raw_panel, on='dv', how='left')
            # except Exception as e:
            #     print(f"Error merging dataframes: {e}")
            #     return [panel_df,template,raw_panel]

            # Defaults for missing rows
            if 'var' not in panel_df.columns:
                panel_df['var'] = this_effect_types
            else:
                panel_df['var'] = panel_df['var'].fillna(this_effect_types)

            if 'color' not in panel_df.columns:
                panel_df['color'] = '#C7C5B8'
            else:
                panel_df['color'] = panel_df['color'].fillna('#C7C5B8')

            # rpw: 0 for lowrpw_list, 1 otherwise
            lowrpw = set(cat_map.get('lowrpw_list', []))
            lowrpw = set(cat_map.get('lowrpw_list', []))
            if 'rpw' not in panel_df.columns:
                panel_df['rpw'] = np.where(panel_df['dv'].isin(lowrpw), 0, 1).astype(int)
            else:
                mask = panel_df['rpw'].isna()
                panel_df.loc[mask, 'rpw'] = np.where(
                    panel_df.loc[mask, 'dv'].isin(lowrpw), 0, 1
                ).astype(int)
                panel_df['rpw'] = panel_df['rpw'].astype(int)

            # Ensure required plotting columns exist (will be NaN for missing DVs)
            cols_needed = ['prob_above_0','prob_below_0','Estimate','l-95% CI','u-95% CI','high_arrow','low_arrow']
            for cn in cols_needed:
                if cn not in panel_df.columns:
                    panel_df[cn] = np.nan

            panel_df = panel_df.reset_index(drop=True)
            x_positions = np.arange(len(panel_df))

            plotting_data = {cname: panel_df[cname] for cname in ['prob_above_0','prob_below_0','Estimate','l-95% CI','u-95% CI','color','dv','high_arrow','low_arrow','rpw']}
            xlabs = [label_dict[x] for x in plotting_data['dv']]

            # ----- Probability bars -----
            max_val = 100
            y_buffer = 2
            ax.set_ylim(-(max_val + y_buffer), max_val + y_buffer)
            prob_bar_width = 0.7
            prob_bar_alpha = 0.6

            pos_prob_bars = ax.bar(
                x_positions, plotting_data['prob_above_0'],
                width=prob_bar_width, color=plotting_data['color'], label='prob_above_0',
                alpha=prob_bar_alpha, edgecolor='white', linewidth=1.5
            )
            neg_prob_bars = ax.bar(
                x_positions, plotting_data['prob_below_0'],
                width=prob_bar_width, color=plotting_data['color'], label='prob_below_0',
                alpha=prob_bar_alpha, edgecolor='white', linewidth=1.5
            )

            if rpw_mark:
                for bars in [pos_prob_bars, neg_prob_bars]:
                    for i, bar in enumerate(bars):
                        try:
                            if int(plotting_data['rpw'].iloc[i]) == 0:
                                bar.set_linewidth(2)
                                bar.set_linestyle('dashed')
                        except Exception:
                            pass

            # Draw an 'X' at y=0 where both probabilities are NaN (DV missing)
            missing_mask = panel_df[['prob_above_0','prob_below_0']].isna().all(axis=1)
            nan_y = np.where(missing_mask, 0, np.nan)
            ax.scatter(x_positions, nan_y, marker='X', s=160, linewidths=2,
                        facecolor="#5A5A5A", edgecolor="#5A5A5A")

            ax.axhline(y=95, color='#C7C5B8', linestyle='--', alpha=0.75, zorder=0)
            ax.axhline(y=-95, color='#C7C5B8', linestyle='--', alpha=0.75, zorder=0)

            if c == 0:
                ax.set_ylabel('Posterior Probability of Effect', fontsize=12, color='#6e6e6e')
                ax.tick_params(axis='y', colors='#6e6e6e', labelsize=10)
            else:
                ax.tick_params(axis='y', labelleft=False)

            # # ----- Beta axis -----
            # ax2 = ax.twinx()
            # bmax = float(max(1.0, np.nanmax(np.abs(panel_df[['l-95% CI','u-95% CI','Estimate']].values))))
            # ax2.set_ylim(-bmax - 0.4, bmax + 0.4)
            # ci_bar_width = 0.08
            # ci_heights = plotting_data['u-95% CI'] - plotting_data['l-95% CI']
            # ax2.bar(x_positions, ci_heights, bottom=plotting_data['l-95% CI'], width=ci_bar_width, color='gray', alpha=1)
            # ax2.scatter(x_positions, plotting_data['high_arrow'], marker=6, s=200, linewidths=1, facecolor='gray', edgecolor='gray')
            # ax2.scatter(x_positions, plotting_data['low_arrow'], marker=11, s=200, linewidths=1, facecolor='gray', edgecolor='gray')
            # ax2.scatter(x_positions, plotting_data['Estimate'], marker='.', s=200, linewidths=3, facecolor='#5A5A5A', edgecolor='#5A5A5A')

            # if c == (len(dvtype_list) - 1):
            #     ax2.set_ylabel('Beta Coefficient 95% CI', fontsize=12, color='gray')
            #     ax2.tick_params(axis='y', colors='gray', labelsize=10)
            # else:
            #     ax2.tick_params(axis='y', labelright=False)

            # for spine_set in [ax, ax2]:
            #     spine_set.spines['top'].set_visible(False)
            # ax.spines['right'].set_visible(False)
            # ax.spines['left'].set_color('#C7C5B8')
            # ax2.spines['left'].set_visible(False)
            # ax2.spines['right'].set_color('gray')

            # ax.set_xticks(x_positions)
            # ax.set_xticklabels(xlabs, rotation=45, ha='right')
            # ax.tick_params(axis='x', pad=16, labelsize=10)

            # if r == 0:
            #     col_name = cat_map.get(f"{dv_cat}_name", dv_cat)
            #     ax.set_title(col_name, fontsize=13, pad=8)
            # if c == 0:
            #     ax.text(-0.12, 1.08, effect_types_label_map.get(this_effect_types, this_effect_types),
            #             transform=ax.transAxes, ha='left', va='bottom',
            #             fontsize=12, color='#333', rotation=0)

            results_by_panel[(this_effect_types, dv_cat)] = (plotting_data, x_positions, xlabs, panel_df)

    plt.tight_layout()

    if saveit:
        effect_typesname = "_".join(effect_types_list)
        dvname = "_".join(dvtype_list)
        # os.makedirs(f"{savepath}/{effect_types_list[0]}", exist_ok=True)
        outpath = f"{savepath}.tiff"
        plt.savefig(outpath, format='tiff')
        print(f"Saving {outpath}")

    if showme:
        print(f"effect_typess: {', '.join(effect_types_list)}")
        %matplotlib qt
        plt.show()
    else:
        plt.close()

    single = (len(dvtype_list) == 1 and len(effect_types_list) == 1)
    if single:
        return results_by_panel[(effect_types_list[0], dvtype_list[0])]
    return results_by_panel

# fullcovs = ["covariateslife","covariates6month","covariatesmonth"]
# stripped = ["life_stripped","sixmonth_stripped","month_stripped"]
# unis = ["life_uneffect_typesariate","sixmonth_uneffect_typesariate","month_uneffect_typesariate"]
fullcovs = ["covariateslife","covariatesmonth"]
stripped = ["life_stripped","month_stripped"]
unis = ["life_uneffect_typesariate","month_uneffect_typesariate"]

for mod, lab in zip([fullcovs,stripped,unis], ['fullcovariates','stripped','unis']):
    thisdf = results[results['covariates'].isin(mod)]  # was: isin([mod])
    test = results_subplots_per_effect_types_wnans(
        thisdf,
        # effect_types=['psycheduse_life_nomic',"psycheduse_6month_nomic",'psycheduse_month_nomic'],
        effect_types=['psycheduse_life_nomic','psycheduse_month_nomic'],
        dvtypes=['clinvars','prl','vch','ach'],
        savepath=f"{basepath}/{lab}",
        showme=True,
        saveit=True,
        rpw_mark=True
    )

for mod in ["covariatesrecency","recency_stripped","recency_uneffect_typesariate"]:
    thisdf = results[results['covariates'].isin([mod])]
    test = results_subplots_per_effect_types_wnans(
        thisdf,
        effect_types=['psych_dayslastuse_nomicro'],
        dvtypes=['clinvars','prl','vch','ach'],
        savepath=f"{basepath}/{mod}",
        showme=True,
        saveit=True,
        rpw_mark=True
        )
