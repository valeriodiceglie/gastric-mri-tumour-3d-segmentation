function ci = bootMedianCI(x, B, seed)
%BOOTMEDIANCI 95% confidence interval of the median (percentile bootstrap over patients).
    if nargin < 2 % default: 2000 resamples
        B = 2000;
    end 
    if nargin < 3 % default seed, so the interval is reproducible
        seed = 42; 
    end
    x = x(~isnan(x)); % ignore patients without a value
    n = numel(x); % number of patients
    rs = RandStream('mt19937ar', 'Seed', seed); % private generator: the global one is not touched
    m = zeros(B, 1); % median of each resample
    % draw n patients with replacement and take their median, B times
    for b = 1:B
        m(b) = median(x(randi(rs, n, n, 1))); 
    end
    ci = prctile(m, [2.5 97.5]); % 95% CI = 2.5th and 97.5th percentiles of the medians
end
