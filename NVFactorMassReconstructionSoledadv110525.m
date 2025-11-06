%Author: Christian Pelayo
%Affiliation: Scripps Institution of Oceanography
%Purpose: Compares mass of NV OFG and NV PMF factors at Soledad
%Makes Figure S2 and S5
%Date Last Edited: 11/05/25

clear
clc
%close all

cd 'D:\EPCAPE Correlations'

%% --- Load Concentration Tables ---
% Keep only the most recent, relevant dataset
Conc_T = readtable('UCSDLibraryFTIRv102125 - -30highlow.csv');

% Load auxiliary tables
TTraj = readtable('EPCAPE_trajectory_cluster_UTC_updated.csv');
T_APS = readtable('CombinedAPSData.csv');

%% --- Apply Data Filters ---
condition1 = Conc_T.x3OFG == 1;
condition3 = Conc_T.MaintenanceFlag == 0;
condition4 = Conc_T.FilterMask == 1;
condition5 = Conc_T.volume > 3;

combinedCondition = condition1 & condition3 & condition4 & condition5;
Conc_T = Conc_T(combinedCondition, :);

%% --- Custom Colors ---
customColors = [...
    1   0   1;        % Alcohol - Magenta
    0   0   1;        % Alkane - Blue
    1   0.5 0;        % Amine - Orange
    0   1   0;        % Acid - Green
    0   0.5 0.5];     % Carbonyl - Teal

%% --- Load PMF Factors ---
cd 'C:\PMF\100625SolAmmSub30\soln_040'
G_Array = table2array(readtable('G_FACTOR.TXT'));
cd 'C:\PMF\100625SolAmmSub30'
samplenames = textscan(fopen('samples.txt', 'r'), '%s', 'Delimiter', '\n');
samplenames = samplenames{1};
[isMatch, idx] = ismember(samplenames, Conc_T.FilterID);
Conc_T_Rearrange = Conc_T(idx(isMatch), :);

% --- 2F Solution ---
Conc_T_Rearrange.G_Factor_2F_Alcohol = G_Array(:,1)*0.24 + G_Array(:,2)*1.05;
Conc_T_Rearrange.G_Factor_2F_Alkane  = G_Array(:,1)*7.1  + G_Array(:,2)*3.4;
Conc_T_Rearrange.G_Factor_2F_Amine   = G_Array(:,1)*0.25 + G_Array(:,2)*1.8;
Conc_T_Rearrange.G_Factor_2F_Acid    = G_Array(:,1)*2.62 + G_Array(:,2)*0;
Conc_T_Rearrange.G_Factor_2F_Carb    = G_Array(:,1)*0    + G_Array(:,2)*3.64;

%% --- 3F to 6F Solutions ---
solDirs = {'soln_067','soln_094','soln_121','soln_148'};
for s = 1:numel(solDirs)
    cd(['C:\PMF\100625SolAmmSub30\' solDirs{s}])
    G_Array = table2array(readtable('G_FACTOR.TXT'));
    factorNum = s + 2;
    switch factorNum
        case 3
            Conc_T_Rearrange.G_Factor_3F_Alcohol = G_Array(:,1)*0.22 + G_Array(:,2)*2.1  + G_Array(:,3)*0.048;
            Conc_T_Rearrange.G_Factor_3F_Alkane  = G_Array(:,1)*5.3  + G_Array(:,2)*0    + G_Array(:,3)*6.8;
            Conc_T_Rearrange.G_Factor_3F_Amine   = G_Array(:,1)*0.048+ G_Array(:,2)*1.86 + G_Array(:,3)*0.58;
            Conc_T_Rearrange.G_Factor_3F_Acid    = G_Array(:,1)*0.449+ G_Array(:,2)*0    + G_Array(:,3)*2.17;
            Conc_T_Rearrange.G_Factor_3F_Carb    = G_Array(:,1)*0    + G_Array(:,2)*1.96 + G_Array(:,3)*2.04;
        case 4
            Conc_T_Rearrange.G_Factor_4F_Alcohol = G_Array(:,1)*0.48 + G_Array(:,2)*0.18 + G_Array(:,3)*5.35 + G_Array(:,4)*0.13;
            Conc_T_Rearrange.G_Factor_4F_Alkane  = G_Array(:,1)*7.12 + G_Array(:,2)*4.39+ G_Array(:,3)*0.693+ G_Array(:,4)*1.83;
            Conc_T_Rearrange.G_Factor_4F_Amine   = G_Array(:,1)*0.273+ G_Array(:,2)*0.096+ G_Array(:,3)*0.318+ G_Array(:,4)*1.88;
            Conc_T_Rearrange.G_Factor_4F_Acid    = G_Array(:,1)*2.30 + G_Array(:,2)*0.76 + G_Array(:,3)*0    + G_Array(:,4)*0.065;
            Conc_T_Rearrange.G_Factor_4F_Carb    = G_Array(:,1)*1.32 + G_Array(:,2)*0    + G_Array(:,3)*0    + G_Array(:,4)*3.1823;
        case 5
            Conc_T_Rearrange.G_Factor_5F_Alcohol = G_Array(:,1)*0.46 + G_Array(:,2)*5.10 + G_Array(:,3)*0.36 + G_Array(:,4)*0.096 + G_Array(:,5)*0.1205;
            Conc_T_Rearrange.G_Factor_5F_Alkane  = G_Array(:,1)*6.07 + G_Array(:,2)*0.845+ G_Array(:,3)*2.97 + G_Array(:,4)*3.19  + G_Array(:,5)*0;
            Conc_T_Rearrange.G_Factor_5F_Amine   = G_Array(:,1)*0.228+ G_Array(:,2)*0.444+ G_Array(:,3)*0.113+ G_Array(:,4)*0.0098+ G_Array(:,5)*1.85;
            Conc_T_Rearrange.G_Factor_5F_Acid    = G_Array(:,1)*0    + G_Array(:,2)*0    + G_Array(:,3)*0    + G_Array(:,4)*0.0153+ G_Array(:,5)*0;
            Conc_T_Rearrange.G_Factor_5F_Carb    = G_Array(:,1)*0    + G_Array(:,2)*0    + G_Array(:,3)*3.723+ G_Array(:,4)*0     + G_Array(:,5)*2.262;
        case 6
            Conc_T_Rearrange.G_Factor_6F_Alcohol = G_Array(:,1)*0.294 + G_Array(:,2)*0.054 + G_Array(:,3)*0.854 + G_Array(:,4)*0.179 + G_Array(:,5)*0.395 + G_Array(:,6)*1.664;
            Conc_T_Rearrange.G_Factor_6F_Alkane  = G_Array(:,1)*2.852 + G_Array(:,2)*1.992 + G_Array(:,3)*2.938 + G_Array(:,4)*0     + G_Array(:,5)*0.816 + G_Array(:,6)*5.817;
            Conc_T_Rearrange.G_Factor_6F_Amine   = G_Array(:,1)*0.861 + G_Array(:,2)*0     + G_Array(:,3)*0.060 + G_Array(:,4)*1.200 + G_Array(:,5)*0     + G_Array(:,6)*0.135;
            Conc_T_Rearrange.G_Factor_6F_Acid    = G_Array(:,1)*0.088 + G_Array(:,2)*0.273 + G_Array(:,3)*0.103 + G_Array(:,4)*0     + G_Array(:,5)*0     + G_Array(:,6)*2.486;
            Conc_T_Rearrange.G_Factor_6F_Carb    = G_Array(:,1)*3.165 + G_Array(:,2)*0     + G_Array(:,3)*0     + G_Array(:,4)*0.444 + G_Array(:,5)*1.839 + G_Array(:,6)*0;
    end
end

Conc_T_Rearrange = sortrows(Conc_T_Rearrange, 'Start');

%% --- ARMTRAJ Processing ---
cd 'D:\EPCAPE Correlations'
Start = Conc_T_Rearrange.Start;
Stop = Conc_T_Rearrange.Stop;
Traj_Time = TTraj.DatetimeUTC;
Traj = TTraj.ARMTRAJSFC_FT;
TrajSegments = cell(length(Start), 1);

for i = 1:length(Start)
    idx = Traj_Time >= Start(i) & Traj_Time <= Stop(i);
    TrajSegments{i} = Traj(idx);
end

ARMTRAJ58 = NaN(size(TrajSegments));
for i = 1:length(TrajSegments)
    values = TrajSegments{i};
    if numel(values) >= 8
        [uniqueValues, ~, idx] = unique(values);
        counts = accumarray(idx, 1);
        matchIdx = counts >= 5;
        if any(matchIdx)
            ARMTRAJ58(i) = uniqueValues(matchIdx);
        end
    end
end

Conc_T_Rearrange.ARMTRAJ58 = ARMTRAJ58;

T_Traj1 = Conc_T_Rearrange(ARMTRAJ58 == 1, :);
T_Traj2 = Conc_T_Rearrange(ARMTRAJ58 == 2, :);
T_Traj3 = Conc_T_Rearrange(ARMTRAJ58 == 3, :);
T_Traj4 = Conc_T_Rearrange(ARMTRAJ58 == 4, :);
T_Traj5 = Conc_T_Rearrange(ARMTRAJ58 == 5, :);
%%
% Copy original table to new table
Conc_T_Rearrange_BDL = Conc_T_Rearrange;

% Variables and corresponding G_Factor columns prefixes
vars = {'Alcohol_Sum_', 'Alkane', 'Amine', 'Acid_Sum_', 'Carbonyl'};
% Corresponding G_Factor base names (suffixes start with 2F to 6F)
GF_bases = {'Alcohol', 'Alkane', 'Amine', 'Acid', 'Carb'};

% Loop through each variable
for v = 1:length(vars)
    varName = vars{v};
    GF_base = GF_bases{v};
    
    % Find rows where the variable is zero or missing
    zeroIdx = Conc_T_Rearrange_BDL.(varName) == 0 | isnan(Conc_T_Rearrange_BDL.(varName));
    
    % Loop through G_Factor_2F_ to G_Factor_6F_ columns for this variable
    for factorNum = 2:5
        colName = sprintf('G_Factor_%dF_%s', factorNum, GF_base);
        if ismember(colName, Conc_T_Rearrange_BDL.Properties.VariableNames)
            % Set to zero where var == 0
            Conc_T_Rearrange_BDL.(colName)(zeroIdx) = 0;
        else
            warning('Column %s not found in table.', colName);
        end
    end
end


% Define compounds and corresponding G_Factor bases
compounds = {'Alcohol_Sum_', 'Alkane', 'Amine', 'Acid_Sum_', 'Carbonyl'};
GF_bases = {'Alcohol', 'Alkane', 'Amine', 'Acid', 'Carb'};

% Colors
pointColor = [0.3 0.3 0.35]; % greyish scatter
lineColor = [0.1 0.1 0.15];  % darker line

figure(2500)

for factorNum = 2:5
    nexttile(factorNum - 1 + 4)

    % Sum compounds for all rows
    sumCompounds = zeros(height(Conc_T_Rearrange_BDL), 1);
    for c = 1:length(compounds)
        sumCompounds = sumCompounds + Conc_T_Rearrange_BDL.(compounds{c});
    end

    % Sum corresponding G_Factor columns for this factorNum
    sumGFactor = zeros(height(Conc_T_Rearrange_BDL), 1);
    for c = 1:length(GF_bases)
        colName = sprintf('G_Factor_%dF_%s', factorNum, GF_bases{c});
        if ismember(colName, Conc_T_Rearrange_BDL.Properties.VariableNames)
            sumGFactor = sumGFactor + Conc_T_Rearrange_BDL.(colName);
        else
            warning('Column %s not found in table.', colName);
        end
    end

    % Remove NaNs
    validIdx = ~isnan(sumCompounds) & ~isnan(sumGFactor);
    x = sumCompounds(validIdx);
    y = sumGFactor(validIdx);

    % Scatter plot
    scatter(x, y, 50, 'filled', 'MarkerFaceColor', pointColor)
    hold on; grid on

    % Axis labels & title
    xlabel('Campaign OM (µg/m³)', 'FontSize', 14)
    ylabel(sprintf('PMF OM (µg/m³)'), 'FontSize', 16)
    title(sprintf('PMF %dF Solution', factorNum), 'FontWeight', 'bold')

    % Fit line and stats textbox
    if numel(x) > 1
        p = polyfit(x, y, 1);
        yfit = polyval(p, x);
        plot(x, yfit, '-', 'Color', lineColor, 'LineWidth', 2)

        [R, P] = corrcoef(x, y);
        r = R(1,2);
        pval = P(1,2);
        m = p(1);
        b = p(2);

        % Format textbox string
statsStr = sprintf('%dF Solution\nR = %.2f\np = %.2f\nm = %.2f\n', ...
    factorNum, r, pval, m);

        % Place textbox in top left corner inside plot
        xLimits = xlim;
        yLimits = ylim;
        xPos = xLimits(1) + 0.05 * range(xLimits);
        yPos = yLimits(2) - 0.15 * range(yLimits);

        text(xPos, yPos, statsStr, 'FontSize', 14, ...
            'Margin', 5, 'VerticalAlignment', 'top')
    end

    box on
    grid on
end

nexttile(2+4)
ylabel('')
title('')
nexttile(3+4)
ylabel('')
title('')
nexttile(4+4)
ylabel('')
title('')

nexttile(2+4)

nexttile(1+4)
xlabel('')
ylim([0 5])
title('')
text(0.02, 0.95, 'b) Mt. Soledad', 'Units', 'normalized', ...
    'FontSize', 14, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');

nexttile(2+4)
xlabel('')
ylim([0 5])
yticklabels('')
nexttile(4+4)
xlabel('')
yticklabels('')
ylim([0 5])
nexttile(3+4)
xlabel('Campaign OM (µg/m³)                                                                 ', 'FontSize', 14)
ylim([0 5])
yticklabels('')
%%
% Logical index where all specified variables are > 0
idx = Conc_T_Rearrange.Alcohol_Sum_ > 0 & ...
      Conc_T_Rearrange.Acid_Sum_ > 0 & ...
      Conc_T_Rearrange.Amine > 0 & ...
      Conc_T_Rearrange.Alkane > 0;

% Filtered table
Conc_T_filtered = Conc_T_Rearrange(idx, :);

% Display number of rows
fprintf('Number of rows where all variables > 0: %d\n', height(Conc_T_filtered));


%%
figure(3000)

% --- Loop over categories ---
trajGroups = {1, 2, 3, 4, 5};
titles = {'ARMTRAJ58 = 1–5', 'ARMTRAJ58 = 1', 'ARMTRAJ58 = 2', ...
          'ARMTRAJ58 = 3', 'ARMTRAJ58 = 4', 'ARMTRAJ58 = 5'};

for i = 1:length(trajGroups)
    % Compute tile index to go down the first column first
    tileIndex = 2*(i-1)+1; % 1,3,5,7,9,11
    nexttile(tileIndex);

    % Filter data
    validTraj = ismember(Conc_T_Rearrange_BDL.ARMTRAJ58, trajGroups{i});
    T = Conc_T_Rearrange_BDL(validTraj, :);

    % Compute x and y
    x = T.Alcohol_Sum_ + T.Alkane + T.Amine + T.Acid_Sum_ + T.Carbonyl;
    y = T.G_Factor_4F_Alcohol + T.G_Factor_4F_Alkane + ...
        T.G_Factor_4F_Amine + T.G_Factor_4F_Acid + T.G_Factor_4F_Carb;

    % Remove NaNs
    validIdx = ~isnan(x) & ~isnan(y);
    x = x(validIdx);
    y = y(validIdx);

    % Scatter plot
    scatter(x, y, 25, 'k', 'filled');
    hold on;

    % Line of best fit
    if numel(x) > 1
        p = polyfit(x, y, 1);  % p(1) = slope, p(2) = intercept
        yfit = polyval(p, x);
        plot(x, yfit, 'k-', 'LineWidth', 1.2);
        m = p(1); % slope
        [r, pval] = corr(x, y, 'rows', 'complete');
    else
        m = NaN; r = NaN; pval = NaN;
    end

    % Labels
    xlabel('Total Compound Concentration (\mug/m^3)');
    ylabel('Total G\_Factor 4F');
    title(titles{i}, 'FontSize', 10);

    % Add stats as text inside subplot (top-left)
    n = numel(x);
    textPosX = min(x) + 0.05*(max(x)-min(x));
    textPosY = max(y) - 0.05*(max(y)-min(y));
    statsText = sprintf('n=%d\nm=%.2f\nr=%.2f\np=%.3f', n, m, r, pval);
    text(textPosX, textPosY, statsText, 'FontSize', 9, 'VerticalAlignment', 'top', 'HorizontalAlignment', 'left');

    % Add your name only in first subplot (top-left)
    if i == 1
        text(textPosX, textPosY + 0.1*(max(y)-min(y)), '', ...
            'FontSize', 12, 'FontWeight', 'bold', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
    end

    grid on;
    box on;
end

for i = 1:8
    nexttile(i);
    xlabel(''); % remove x-axis label
end

for i = [2, 4, 6, 8, 10]
    nexttile(i);
    ylabel(''); % remove y-axis label
end

for i = [2:1:10]
    nexttile(i);
    title('')
end

for i = 1:1
    nexttile(i);
    ylabel({'CNW' 'PMF OM (μg/m^3)'}, 'FontSize', 12, 'FontWeight', 'bold');
end

for i = 3:3
    nexttile(i);
    ylabel({'LALB' 'PMF OM (μg/m^3)'}, 'FontSize', 12, 'FontWeight', 'bold');
end

for i = 5:5
    nexttile(i);
    ylabel({'SOU' 'PMF OM (μg/m^3)'}, 'FontSize', 12, 'FontWeight', 'bold');
end

for i = 7:7
    nexttile(i);
    ylabel({'EAS' 'PMF OM (μg/m^3)'}, 'FontSize', 12, 'FontWeight', 'bold');
end

for i = 9:9
    nexttile(i);
    ylabel({'MWE' 'PMF OM (μg/m^3)'}, 'FontSize', 12, 'FontWeight', 'bold');
end

for i = [9, 10]
    nexttile(i);
    xlabel('NV OM (μg/m^3)', 'FontSize', 12, 'FontWeight', 'bold');
end

nexttile(1)
title('Mt. Soledad', 'FontSize', 12, 'FontWeight', 'bold');
xlim([0 5])
ylim([0 5])

nexttile(2)
title('Scripps Pier', 'FontSize', 12, 'FontWeight', 'bold');
xlim([0 4])
ylim([0 4])

nexttile(3)
xlim([0 4])
ylim([0 4])

nexttile(4)
xlim([0 4])
ylim([0 4])

nexttile(5)
xlim([0 3])
ylim([0 3])

nexttile(6)
xlim([0 3])
ylim([0 3])

nexttile(7)
xlim([0 4])
ylim([0 4])

nexttile(8)
xlim([0 4])
ylim([0 4])

nexttile(9)
xlim([0 0.8])
ylim([0 0.8])

nexttile(10)
xlim([0 0.3])
ylim([0 0.3])

for i = [1:8]
    nexttile(i);
    grid off
end