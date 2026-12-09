% MAIN  Run all experiments in order, from the repository root (about 30 minutes).
%   Prepare the data first (README.md, Data). Writes CSV and .mat files to results/;
%   then draw the figures with: python utils/make_figures.py
%   and write the summary tables with: python utils/make_summary.py
%   Quick check of the final method only: checkPipeline (about 1 minute).
addpath('src', 'experiments');
compareModalities;           % which MRI sequence (V, T2_FS, ADC)
tuneStartSlice;              % threshold and morphology on the start slice, one seed
tuneMultiSeed;               % one seed per piece of the tumour
tunePropagation;             % propagation between slices: v1 and v2 (final)
ablationRobustness("dev");   % contribution of each step, robustness, failures
checkPipeline;               % needs ablation_per_patient.csv from the line above
ablationRobustness("test");  % same on the test set, no tuning
analyzeTest;                 % final evaluation on the test set
pipelineSteps;               % intermediate steps on one development patient (Fig. 2)
