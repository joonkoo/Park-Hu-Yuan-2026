rootdir = '/Users/joonkoo/Dropbox/Projects/ModelNum/StimConstruction';
cd(rootdir);

level = 5;

% function for removing rounding error
fRound = @(x,p) round(x .* p) ./ p;

% Number
N = 2 .^ linspace(log2(5),log2(20), level);        % original values: 8, 32
N_r = fRound(N,1);      % real values

% IA
rd = 2 .^ linspace(log2(4.5),log2(9),level);         % original values: 8, 16
rd_r = fRound(rd,2);    % real values
IA = pi * rd .^ 2;

% FA
rf = 2 .^ linspace(log2(45),log2(90), level);     % original values: 120, 240
rf_r = fRound(rf,2);    % real values
FA = pi * rf .^ 2;

% empty matrix to store magnitude values
magval = nan(3*level,5);    % theoretical values; columns: N, IA, FA, TA, Spar
magval_r = nan(3*level,3);  % real values; columns: N, rd, rf
counter = 1;

for iIA = 1 : level
    for iFA = 1 : level
        for iN = 1 : level
            
            % theoretical values
            magval(counter, 1) = N(iN);
            magval(counter, 2) = IA(iIA);
            magval(counter, 3) = FA(iFA);
            magval(counter, 4) = IA(iIA) * N(iN);  % TA
            magval(counter, 5) = FA(iFA) ./ N(iN); % Spar
            
            % real values
            magval_r(counter, 1) = N_r(iN);
            magval_r(counter, 2) = rd_r(iIA);
            magval_r(counter, 3) = rf_r(iFA);
            
            counter = counter + 1;
        end
    end
end

magvalLog = log2(magval);

logN  = magvalLog(:,1);
logSz = magvalLog(:,2) + magvalLog(:,4);
logSp = magvalLog(:,3) + magvalLog(:,5);

% round up to 10e-3 place
logN  = fRound(logN,100);
logSz = fRound(logSz,100);
logSp = fRound(logSp,100);

% min/max Sz
midTA = IA(1) * N(end);
minlogSz = log2(midTA) + log2(IA(1));
maxlogSz = log2(midTA) + log2(IA(end));

% min/max Sp
midSpar = FA(1) ./ N(1);
minlogSp = log2(midSpar) + log2(FA(1));
maxlogSp = log2(midSpar) + log2(FA(end));

% remove rounding error
minlogSz = fRound(minlogSz,100);
maxlogSz = fRound(maxlogSz,100);
minlogSp = fRound(minlogSp,100);
maxlogSp = fRound(maxlogSp,100);

% index within min and max of logSZ and logSp
idx = (logSz >= minlogSz & logSz <= maxlogSz) & (logSp >= minlogSp & logSp <= maxlogSp);

logN  = logN(idx);
logSz = logSz(idx);
logSp = logSp(idx);

magval = magval(idx,:);
magval_r = magval_r(idx,:);

% logN, logSz, and logSP computed from real values
logN_r  = log2(magval_r(:,1));
logSz_r = log2(pi .* magval_r(:,2).^2) + log2(pi * magval_r(:,2).^2 .* magval_r(:,1));
logSp_r = log2(pi .* magval_r(:,3).^2) + log2(pi * magval_r(:,3).^2 ./ magval_r(:,1));

h = figure('Position',[0 0 1600 800]);

subplot(1,2,1);
scatter3(logSz, logSp, logN);
title('Theoretical values');
axis square;

msqerr = mean(sqrt( sum(([logN, logSz, logSp] - [logN_r, logSz_r, logSp_r]) .^ 2, 2) ));

subplot(1,2,2);
scatter3(logSz_r, logSp_r, logN_r);
title(sprintf('Real values; msqerr = %.4f',msqerr));
axis square;

% output struct
stimDim.desc = [sprintf('Generated from dotStimGen_JP.m \n'), ...
    sprintf('logN/Sz/Sp and magval are theoretical values. \n'), ...
    sprintf('The columns for magval represent: N, IA, FA, TA, Spar. \n'), ...
    sprintf('logN_r/Sz_r/Sp_r and magval_r are real values. \n'), ...
    sprintf('The columns for magval represent: N, r_d, r_f. \n'), ...
    ];
    
stimDim.idx = 1:length(logN);

stimDim.logN   = logN;
stimDim.logSz  = logSz;
stimDim.logSp  = logSp;
stimDim.magval = magval;

stimDim.logN_r   = logN;
stimDim.logSz_r  = logSz;
stimDim.logSp_r  = logSp;
stimDim.magval_r = magval_r;

save('stim_recurrent/stimDim.mat', 'stimDim');