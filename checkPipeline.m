% CHECKPIPELINE  Quick check (about 1 minute) to run after any change to the code.
%   1) helpers give the expected results on small examples;
%   2) the final method (segmentCase) reproduces the saved volumetric Dice of the 20 development
%      patients (results/ablationRobustness/dev/ablation_per_patient.csv, column v6).
%   Run from the repository root:  checkPipeline
addpath('src', 'experiments');

%% 1) Helpers
assert(isequal(looSelect([0.9 0.9 0.1; 0.5 0.5 0.8]), [0.5; 0.5; 0.1]));   % the left-out patient does not choose
m = false(4, 4, 3); m(2:3, 2:3, 2) = true;
assert(isequal(volMetrics(m, m), [1 1 0 0]));
s = m; s(:, :, 3) = m(:, :, 2); assert(isequal(volMetrics(m, s), [2/3 0.5 0 0]));
g = paramGrid(struct('a', 0, 'b', ''), 'a', [1 2], 'b', {'x', 'y', 'z'});
assert(isequal([g.a], [1 1 1 2 2 2]) && isequal({g.b}, {'x', 'y', 'z', 'x', 'y', 'z'}));   % last field varies fastest
B = false(20); B(2:4, 2:4) = true; B(10:17, 10:17) = true; B(19, 19) = true;
assert(isequal(pickSeeds(B, [1 1], 5), [13 13; 3 3]));                    % largest piece first; the isolated pixel is dropped
assert(isequal(pickSeeds(B, [1 1], 100), [13 13]));                        % the largest piece is always kept
Pc = methodConfig(); Pc.openMM = 0; Pc.sigmaMM = 0;                        % bright region with a dark seed pixel
I2 = zeros(40); I2(11:30, 11:30) = 1 + 0.2 * mod((11:30)' + (11:30), 2); I2(20, 20) = 0.2;
assert(any(segmentSlice(I2, [20 20], [1 1], Pc), 'all'));                  % with seedFallback the region grows
Pc.seedFallback = false; assert(~any(segmentSlice(I2, [20 20], [1 1], Pc), 'all'));   % without it, the result is empty

%% 2) Final method against the saved results
T = readCases('manifest/dev_cases.csv'); T = T(T.modality == "V", :);
R = readCases('results/ablationRobustness/dev/ablation_per_patient.csv');
for i = 1:height(T)
    [I, S, sp] = readCase(T.img(i), T.seg(i));
    d = diceCoef(segmentCase(int16(I), S, sp), S);
    ref = str2double(R.v6(R.patient_id == T.patient_id(i)));
    assert(abs(d - ref) < 1e-9, '%s: Dice %.6f, salvato %.6f', T.patient_id(i), d, ref);
end
fprintf('checkPipeline: OK (%d pazienti dev identici ai risultati salvati)\n', height(T));
