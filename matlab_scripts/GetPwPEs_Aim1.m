%%%Same as GetPwPEs except we just extract all the PEs and save as a csv
%%%file

% analyzed_data{2, 2}.vch{1, 1}.summary.hgf.est.traj.psi

% Initialize empty cell arrays to store the results
record_ids = {};
task_types = {};
pwPE1_concat = [];
pwPE2_concat = [];

% Loop through each row in the analyzed_data array
for i = 2:length(analyzed_data)

    record_id = analyzed_data{i,1};
    
    % Process 'ach' structure in task_data_auditory
    if ~isempty(analyzed_data{2,3})

        task_type = 'ach'

        % Navigate to the 'psi' field
        % if isfield(task_data, 'summary') && isfield(task_data.summary, 'hgf') && isfield(task_data.summary.hgf, 'est') && isfield(task_data.summary.hgf.est.traj, 'psi')
        analyzed_data{i, 3}.ach_short_t{1, 1}.summary.hgf.est.traj.psi    
        psi_data = task_data.summary.hgf.est.traj.psi;
            
            % Extract the 2nd and 3rd columns (pwPE1 and pwPE2)
            pwPE1 = psi_data(:, 2);
            pwPE2 = psi_data(:, 3);
            
            % Concatenate the data
            record_ids = [record_ids; repmat({record_id}, length(pwPE1), 1)];
            task_types = [task_types; repmat({task_type}, length(pwPE1), 1)];
            pwPE1_concat = [pwPE1_concat; pwPE1];
            pwPE2_concat = [pwPE2_concat; pwPE2];
    end
    
    % Process 'vch' structure in task_data_visual
    if ~isempty(analyzed_data{2,2})
        task_type = 'vch'
        % Navigate to the 'psi' field
            psi_data = analyzed_data{i, 2}.vch{1, 1}.summary.hgf.est.traj.psi;            
            % Extract the 2nd and 3rd columns (pwPE1 and pwPE2)
            pwPE1 = psi_data(:, 2);
            pwPE2 = psi_data(:, 3);
            
            % Concatenate the data
            record_ids = [record_ids; repmat({record_id}, length(pwPE1), 1)];
            task_types = [task_types; repmat({task_type}, length(pwPE1), 1)];
            pwPE1_concat = [pwPE1_concat; pwPE1];
            pwPE2_concat = [pwPE2_concat; pwPE2];
        end
end

% Convert cell arrays to table
T = table(record_ids, task_types, pwPE1_concat, pwPE2_concat, ...
    'VariableNames', {'record_id', 'task_type', 'pwPE1', 'pwPE2'});

% Save the table as a CSV file
writetable(T, '/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/data/post_task_analysis/pwpes_aim1_prelim.csv');
