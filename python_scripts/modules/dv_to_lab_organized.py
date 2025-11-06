dv_to_lab_organized = {
    

    ################################################################
    #### Clinical
    ################################################################
    "clinical":

        # High RPW
        {"high_rpw":{
        'phq9_tot': 'Depression (PHQ9)',
        'aaq_tot_bl': 'INflexibility (AAQ-II)', 
        'pdi_distress': 'Delusion-Related Distress (PDI)', 
        'pdi_total': 'Delusional Ideation (PDI)', 
        'pdi_total_normalized': 'Delusional Ideation (PDI)', 
        'pdi_conviction': 'Delusional Conviction (PDI - Sum)',
        'pdi_conviction_avg': 'Delusional Conviction (PDI - Avg)',
        'pdi_conviction_avg_normalized': 'Delusional Conviction (PDI - Avg)',
        'pdi_conviction_normalized': 'Delusional Conviction (PDI)',
        'pdi_frequency': 'Delusion Frequency (PDI)', 
        'pdi_frequency_normalized': 'Delusion Frequency (PDI)',
        'pdi_distress_normalized': 'Delusion-Related Distress (PDI)',
        'pdi_conviction_avg': 'Average Delusional Conviction (PDI)',
        'pdi_frequency_avg': 'Average Delusional Frequency (PDI)',
        'pdi_distress_avg': 'Average Delusional Distress (PDI)',
        'absorption_tot_bl': 'Absorption (ETAS)', 
        'etas_topdown': 'Absorption (Top-Down)', 
        'etas_topdown_normalized': 'Absorption (Top-Down)',
        'lshs_total': 'Trait Hallucinatory Predisposition (LSHS)', 
        'baggot_total': 'HPPD Sx Count',
        'persistvis_time': 'HPPD Chronicity',
        'persistvis_duration': 'HPPD Sx Duration',
        'persist_vis_yn': 'HPPD History (Y/N)',
        "family_hx_psychosis": "Family History of Psychosis (Y/N)",
        'chr_pos_5plus_weighted': 'Clinical High Risk for Psychosis (YALEPRIME)',
        'pc_5plus_weighted_count': 'Early Psychosis Sx (YALEPRIME -- 5 Item Weighted)',
        "pc_5plus_weighted_count_normalized": 'Early Psychosis Sx (YALEPRIME -- 5 Item Weighted)',

        'caps_total': 'Anomalous Percepts in Past Month (CAPS)',
        'caps_distress': 'Hallucinatory Distress (CAPS)',
        'caps_intrusiveness': 'Hallucinatory Intrusiveness (CAPS)',
        'caps_frequency': 'Hallucinatory Frequency (CAPS)',
        'caps_temporal_lobe': 'CAPS Temporal Lobe Experiences',
        'caps_thought_hear': 'CAPS Thought Hearing Experiences',
        'caps_flooding': 'CAPS Flooding Experiences',
        'caps_avh': 'CAPS AVH Experiences',
        'caps_size': 'CAPS Size Experiences',
        'caps_unknown_source': 'CAPS Unknown Source Experiences',
        'caps_distorted': 'CAPS Distorted Experiences',
        'caps_nonshared': 'CAPS Nonshared Experiences',
        'caps_intensity': 'CAPS Intensity Experiences',
        'caps_vision': 'CAPS Vision Experiences',
        'caps_vision_formed': 'CAPS Vision (Hallucinations)',
        'caps_vision_bottomup': 'CAPS Vision (ASI/Distortion)',
        'caps_vision_frequency': 'CAPS Vision Frequency',
        'caps_vision_distress': 'CAPS Vision Distress',
        'caps_vision_intrusiveness': 'CAPS Vision Intrusiveness',
        'caps_audition': 'CAPS Audition Experiences',
        'caps_smell': 'CAPS Smell Experiences',
        'caps_tactile': 'CAPS Tactile Experiences',
        'caps_taste': 'CAPS Taste Experiences',
        'caps_talking': 'CAPS Talking Experiences'
        },

        # Low RPW
        "low_rpw":
        {'ffmq_total_bl': 'Trait Mindfulness (FFMQ)', 
        'etas_bottomup': 'Absorption (Bottom-Up)', 
        'asi_tot': 'Aberrant Salience (ASI)',
        'asi_tot_normalized': 'Aberrant Salience (ASI)'}
    },

    ################################################################
    ##### PRL
    ################################################################
    "prl":
    # High RPW
    {"high_rpw":
     
     {'perseverative_errors': 'PRL Perseverative Errors', 
    'perseverative_errors_log': 'PRL Perseverative Errors (log)',
    'lose_stay_percent': 'PRL Lose-Stay Rate', 
    'win_switch_percent': 'PRL Win-Switch Rate',
    'omega': 'PRL Learning Rate (ω)',}, 

    # Low RPW
    "low_rpw":
    
    {'regressive_errors': 'PRL JTC Errors', 
    'regressive_errors_log': 'PRL JTC Errors (log)', 
    'win_stay_percent': 'PRL Win-Stay Rate', 
    'lose_switch_percent': 'PRL Lose-Switch Rate', 
    'correct_errors': 'PRL Accuracy',
    'beta': 'PRL Decision Noise (β)',
    'pwPE_negative': 'PRL pwPEs (-)',
    'pwPE_positive': 'PRL pwPEs (+)',
    'pwPE_negative_0': 'PRL pwPEs (-) No Reward',
    'pwPE_positive_0': 'PRL pwPEs (+) No Reward',
    'pwPE_negative_1': 'PRL pwPEs (-) Reward',
    'pwPE_positive_1': 'PRL pwPEs (+) Reward',
    'pwPE_negative_correct': 'PRL pwPEs (-) Correct Choice',
    'pwPE_positive_correct': 'PRL pwPEs (+) Correct Choice',
    'pwPE_negative_incorrect': 'PRL pwPEs (-) Incorrect Choice',
    'pwPE_positive_incorrect': 'PRL pwPEs (+) Incorrect Choice'
    }
    },


    ################################################################
    ##### ACH
    ################################################################
    "ach":
        {# High RPW
        "high_rpw":
        {'ach_nu': 'ACH Prior:Input Weighting',
        # 'ach_nu_log': 'ACH Prior:Input (log)',
        'ach_xprob_median': 'ACH Contingency Belief (xprob)',
        'ach_belief_median': 'ACH Belief in Target Presence',
        'ach_xprob_0': 'Contingency belief (No Target)',
        'ach_xprob_75': 'Contingency belief (75% Trials)',
        'ach_xprob_present': 'Contingency belief (Target Present)',
        'total_ch_trials': 'ACH Trials',
        'ach_bl_yes_0': 'ACH Rate',
        'hits_75': 'ACH Hits (75%)',
        'ach_belief': 'ACH Belief in Target Presence',
        'ach_belief_0': 'ACH Belief in Target Presence (No Target)',
        'ach_belief_75': 'ACH Belief in Target Presence (75% Trials)',
        'ach_belief_present': 'ACH Belief in Target Presence (Target Present)'},

        # Low RPW
        "low_rpw":
        {'ach_omega': 'ACH Belief Evolution Rate (ω)',
        'ach_pwPE_median': 'pwPE (Auditory)',
        'ach_xprob_change': 'ACH Contingency Belief Change (Δxprob)',
        'ach_belief_change': 'ACH Target Presence Belief Change (ΔBelief)',
        'ach_beta': 'ACH Decision Noise (β)',
        'ach_threshold': 'ACH 75% Threshold',
        'ach_pwPE_negative': 'ACH pwPEs (-)',
        'ach_pwPE_positive': 'ACH pwPEs (+)',
        'ach_pwPE_negative_0': 'ACH pwPEs (-) No Target',
        'ach_pwPE_positive_0': 'ACH pwPEs (+) No Target',
        'ach_pwPE_negative_75': 'ACH pwPEs (-) 75% Trials',
        'ach_pwPE_positive_75': 'ACH pwPEs (+) 75% Trials',
        'ach_pwPE_negative_present': 'ACH pwPEs (-) Target Present',
        'ach_pwPE_positive_present': 'ACH pwPEs (+) Target Present',
        }
        },


    ################################################################
    ##### VCH
    ################################################################
    "vch":{
        # High RPW
        "high_rpw":
        {'vch_nu': 'VCH Prior:Input Weighting',
        # 'vch_nu_log': 'VCH Prior:Input (log)',
        'vch_xprob_median': 'VCH Contingency Belief (xprob)',
        'vch_belief_median': 'VCH Belief in Target Presence',
        'vch_xprob_0': 'Contingency belief (No Target)',
        'vch_xprob_75': 'Contingency belief (75% Trials)',
        'vch_xprob_present': 'Contingency belief (Target Present)',
        'total_vch_trials': 'VCH Trials',
        'vch_bl_yes_0': 'VCH Rate',
        'vch_hits_75': 'VCH Hits (75%)',
        'vch_belief': 'VCH Belief in Target Presence',
        'vch_belief_0': 'VCH Belief in Target Presence (No Target)',
        'vch_belief_75': 'VCH Belief in Target Presence (75% Trials)',
        'vch_belief_present': 'VCH Belief in Target Presence (Target Present)'},



        # Low RPW
        "low_rpw":
        {'vch_omega': 'VCH Belief Evolution Rate (ω)',
        'vch_pwPE_median': 'pwPE (Visual)',
        'vch_xprob_change': 'VCH Contingency Belief Change (Δxprob)',
        'vch_belief_change': 'VCH Target Presence Belief Change (ΔBelief)',
        'vch_beta': 'VCH Decision Noise (β)',
        'vch_threshold': 'Visual 75% Threshold',
        'vch_pwPE_negative': 'VCH pwPEs (-)',
        'vch_pwPE_positive': 'VCH pwPEs (+)',
        'vch_pwPE_negative_0': 'VCH pwPEs (-) No Target',
        'vch_pwPE_positive_0': 'VCH pwPEs (+) No Target',
        'vch_pwPE_negative_75': 'VCH pwPEs (-) 75% Trials',
        'vch_pwPE_positive_75': 'VCH pwPEs (+) 75% Trials',
        'vch_pwPE_negative_present': 'VCH pwPEs (-) Target Present',
        'vch_pwPE_positive_present': 'VCH pwPEs (+) Target Present'}
        },

    
    ################################################################
    ##### IVs
    ################################################################
    "ivs":{
        "vasdose_bl": "Last SP Dose (Subjective VAS)",
        "motivation": "Reason for SP use",
        "psyched_lastuse_dose": "Last SP Dose (5 pt rating)",
        }
}
# Variable graveyard
    # 'vch_omega3': 'VCH Omega (3)',
    # 'ach_omega3': 'ACH Omega (3)',