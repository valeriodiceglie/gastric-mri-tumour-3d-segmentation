function T = readCases(csvPath)
%READCASES Read a case list (manifest/<split>_cases.csv) with every column as text,
%   so that patient IDs keep their leading zeros.
    opts = detectImportOptions(csvPath, 'Delimiter', ',', 'FileType', 'text'); % read the columns of the CSV
    opts = setvartype(opts, 'string'); % all text: 0001498199 must not become 1498199
    T = readtable(csvPath, opts);
end
