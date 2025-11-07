%Author: Christian Pelayo
%Affiliation: Scripps Institution of Oceanography
%Purpose: Compares mass of NV OFG and NV PMF factors at Pier
%Makes Figure S2 and S5
%Date Last Edited: 11/05/25

% Clear workspace
clear
clc
close all

% Read in FTIR data
cd 'D:\EPCAPE Correlations'
Conc_T = readtable('UCSDLibraryFTIRv102125 - -30highlow.csv');
TTraj = readtable('EPCAPE_trajectory_cluster_UTC_updated.csv');
T_APS = readtable('CombinedAPSData.csv');
x3OFG       = Conc_T.x3OFG == 1;
noMaintenance = Conc_T.MaintenanceFlag == 0;
filterMask   = Conc_T.FilterMask == 4;
volumeMin       = Conc_T.volume > 3;
combinedCondition = x3OFG & noMaintenance & filterMask & volumeMin;
Conc_T = Conc_T(combinedCondition, :);

customColors = [255/255 0 255/255;
                0 0 255/255;
                255/255 128/255 0;
                0 1 0;
                0 128/255 128/255];

% Read in PMF 2F to 6F data and add to table
cd 'C:\PMF\100625PierAmmSub30v2\soln_040'
G_Table = readtable('G_FACTOR.TXT');
F_Table = readtable('F_FACTOR.TXT');
G_Array = table2array(G_Table);
F_Array = table2array(F_Table);
cd 'C:\PMF\100625PierAmmSub30v2'
fid = fopen('samples.txt', 'r');
samplenames = textscan(fid, '%s', 'Delimiter', '\n');
samplenames = samplenames{1};
[isMatch, idx] = ismember(samplenames, Conc_T.FilterID);
Conc_T_Rearrange = Conc_T(idx(isMatch), :);
Conc_T_Rearrange.G_Factor_2F_Alcohol = G_Array(:,1).*0.20 + G_Array(:,2).*4.3;
Conc_T_Rearrange.G_Factor_2F_Alkane = G_Array(:,1).*7.9 + G_Array(:,2).*2.46;
Conc_T_Rearrange.G_Factor_2F_Amine = G_Array(:,1).*0.21 + G_Array(:,2).*0.77;
Conc_T_Rearrange.G_Factor_2F_Acid = G_Array(:,1).*2.53 + G_Array(:,2).*0;
Conc_T_Rearrange.G_Factor_2F_Carb = G_Array(:,1).*0 + G_Array(:,2).*3.4;

cd 'C:\PMF\100625PierAmmSub30v2\soln_067'
G_Table = readtable('G_FACTOR.TXT');
F_Table = readtable('F_FACTOR.TXT');
G_Array = table2array(G_Table);
F_Array = table2array(F_Table);
cd 'C:\PMF\100625PierAmmSub30v2'
fid = fopen('samples.txt', 'r');
samplenames = textscan(fid, '%s', 'Delimiter', '\n');
samplenames = samplenames{1};
[isMatch, idx] = ismember(samplenames, Conc_T.FilterID);
Conc_T_Rearrange.G_Factor_3F_Alcohol = G_Array(:,1).*0.21 + G_Array(:,2).*0.23 + G_Array(:,3).*5.13;
Conc_T_Rearrange.G_Factor_3F_Alkane = G_Array(:,1).*6.92 + G_Array(:,2).*3.49 + G_Array(:,3).*0.42;
Conc_T_Rearrange.G_Factor_3F_Amine = G_Array(:,1).*0.121 + G_Array(:,2).*6.29 + G_Array(:,3).*0.463;
Conc_T_Rearrange.G_Factor_3F_Acid = G_Array(:,1).*0 + G_Array(:,2).*0.00 + G_Array(:,3).*0;
Conc_T_Rearrange.G_Factor_3F_Carb = G_Array(:,1).*0 + G_Array(:,2).*4.73 + G_Array(:,3).*1.73;

cd 'C:\PMF\100625PierAmmSub30v2\soln_094'
G_Table = readtable('G_FACTOR.TXT');
F_Table = readtable('F_FACTOR.TXT');
G_Array = table2array(G_Table);
F_Array = table2array(F_Table);
cd 'C:\PMF\100625PierAmmSub30v2'
fid = fopen('samples.txt', 'r');
samplenames = textscan(fid, '%s', 'Delimiter', '\n');
samplenames = samplenames{1};
[isMatch, idx] = ismember(samplenames, Conc_T.FilterID);

Conc_T_Rearrange.G_Factor_4F_Alcohol = G_Array(:,1).*4.3 + G_Array(:,2).*0.42 + G_Array(:,3).*0.344 + G_Array(:,4).*0.182;
Conc_T_Rearrange.G_Factor_4F_Alkane = G_Array(:,1).*0.4817 + G_Array(:,2).*5.335+ G_Array(:,3).*2.89 + G_Array(:,4).*3.78;
Conc_T_Rearrange.G_Factor_4F_Amine = G_Array(:,1).*0.522 + G_Array(:,2).*0.305 + G_Array(:,3).*0.53 + G_Array(:,4).*0;
Conc_T_Rearrange.G_Factor_4F_Acid = G_Array(:,1).*0.018 + G_Array(:,2).*2.11 + G_Array(:,3).*0 + G_Array(:,4).*0.371;
Conc_T_Rearrange.G_Factor_4F_Carb = G_Array(:,1).*0.16 + G_Array(:,2).*0 + G_Array(:,3).*4.55 + G_Array(:,4).*0;
cd 'C:\PMF\100625PierAmmSub30v2\soln_121'
G_Table = readtable('G_FACTOR.TXT');
F_Table = readtable('F_FACTOR.TXT');
G_Array = table2array(G_Table);
F_Array = table2array(F_Table);

cd 'C:\PMF\100625PierAmmSub30v2'
fid = fopen('samples.txt', 'r');
samplenames = textscan(fid, '%s', 'Delimiter', '\n');
samplenames = samplenames{1};
[isMatch, idx] = ismember(samplenames, Conc_T.FilterID);
Conc_T_Rearrange.G_Factor_5F_Alcohol = G_Array(:,1).*0.118 + G_Array(:,2).*0.42 + G_Array(:,3).*4.05 + G_Array(:,4).*0.085 + G_Array(:,5).*0.054;
Conc_T_Rearrange.G_Factor_5F_Alkane = G_Array(:,1).*1.14 + G_Array(:,2).*5.47 + G_Array(:,3).*0.44 + G_Array(:,4).*3.26 + G_Array(:,5).*3.09;
Conc_T_Rearrange.G_Factor_5F_Amine = G_Array(:,1).*1.26 + G_Array(:,2).*0.147 + G_Array(:,3).*0.3955 + G_Array(:,4).*0.000 + G_Array(:,5).*0.049;
Conc_T_Rearrange.G_Factor_5F_Acid = G_Array(:,1).*0 + G_Array(:,2).*0 + G_Array(:,3).*0 + G_Array(:,4).*0.0 + G_Array(:,5).*0;
Conc_T_Rearrange.G_Factor_5F_Carb = G_Array(:,1).*2.08 + G_Array(:,2).*0 + G_Array(:,3).*0.00 + G_Array(:,4).*0.1449 + G_Array(:,5).*3.66;

cd 'C:\PMF\100625PierAmmSub30v2\soln_148'
G_Table = readtable('G_FACTOR.TXT');
F_Table = readtable('F_FACTOR.TXT');
G_Array = table2array(G_Table);
F_Array = table2array(F_Table);
cd 'C:\PMF\100625PierAmmSub30v2'
fid = fopen('samples.txt', 'r');
samplenames = textscan(fid, '%s', 'Delimiter', '\n');
samplenames = samplenames{1};
[isMatch, idx] = ismember(samplenames, Conc_T.FilterID);
Conc_T_Rearrange.G_Factor_6F_Alcohol = G_Array(:,1).*0.29406 + G_Array(:,2).*0.054 + G_Array(:,3).*0.85394 + G_Array(:,4).*0.17909 + G_Array(:,5).*0.39541 + G_Array(:,6).*1.6635;
Conc_T_Rearrange.G_Factor_6F_Alkane = G_Array(:,1).*2.8517 + G_Array(:,2).*1.9922 + G_Array(:,3).*2.9378 + G_Array(:,4).*0 + G_Array(:,5).*0.8156 + G_Array(:,6).*5.8167;
Conc_T_Rearrange.G_Factor_6F_Amine = G_Array(:,1).*0.8605 + G_Array(:,2).*0 + G_Array(:,3).*0.0602 + G_Array(:,4).*1.2002 + G_Array(:,5).*0 + G_Array(:,6).*0.1347;
Conc_T_Rearrange.G_Factor_6F_Acid = G_Array(:,1).*0.088 + G_Array(:,2).*0.2727 + G_Array(:,3).*0.1031 + G_Array(:,4).*0 + G_Array(:,5).*0 + G_Array(:,6).*2.4862;
Conc_T_Rearrange.G_Factor_6F_Carb = G_Array(:,1).*3.1646 + G_Array(:,2).*0 + G_Array(:,3).*0 + G_Array(:,4).*0.444 + G_Array(:,5).*1.8394 + G_Array(:,6).*0;

Conc_T_Rearrange = sortrows(Conc_T_Rearrange, 'Start');

% Read in back-trajectory data and add to table
cd 'D:\EPCAPE Correlations'
TTraj = readtable('EPCAPE_trajectory_cluster_UTC_updated.csv');
Start = Conc_T_Rearrange.Start;
Stop = Conc_T_Rearrange.Stop;
Traj_Time = TTraj.DatetimeUTC;
Traj = TTraj.ARMTRAJSFC;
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

customColors = [255/255 0 255/255;
                0 0 255/255;
                255/255 128/255 0;
                0 1 0;
                0 128/255 128/255];

% Compare only ADL values
Conc_T_Rearrange_NoHydrate = Conc_T_Rearrange(Conc_T_Rearrange.HydrateMask041924 == 0, :);
Conc_T_Rearrange_BDL = Conc_T_Rearrange_NoHydrate;

vars = {'Alcohol_Sum_', 'Alkane', 'Amine', 'Acid_Sum_', 'Carbonyl'};
GF_bases = {'Alcohol', 'Alkane', 'Amine', 'Acid', 'Carb'};
for v = 1:length(vars)
    varName = vars{v};
    GF_base = GF_bases{v};
    zeroIdx = Conc_T_Rearrange_BDL.(varName) == 0 | isnan(Conc_T_Rearrange_BDL.(varName));
    for factorNum = 2:5
        colName = sprintf('G_Factor_%dF_%s', factorNum, GF_base);
        if ismember(colName, Conc_T_Rearrange_BDL.Properties.VariableNames)
            Conc_T_Rearrange_BDL.(colName)(zeroIdx) = 0;
        else
            warning('Column %s not found in table.', colName);
        end
    end
end

compounds = {'Alcohol_Sum_', 'Alkane', 'Amine', 'Acid_Sum_', 'Carbonyl'};
GF_bases = {'Alcohol', 'Alkane', 'Amine', 'Acid', 'Carb'};

pointColor = [0.3 0.3 0.35];
lineColor = [0.1 0.1 0.15];

%% Figure S2
figure(2500)
t = tiledlayout(2,4);
t.TileSpacing = 'compact';
t.Padding = 'compact';
for factorNum = 2:5
    nexttile(factorNum - 1)
    sumCompounds = zeros(height(Conc_T_Rearrange_BDL), 1);
    for c = 1:length(compounds)
        sumCompounds = sumCompounds + Conc_T_Rearrange_BDL.(compounds{c});
    end
    sumGFactor = zeros(height(Conc_T_Rearrange_BDL), 1);
    for c = 1:length(GF_bases)
        colName = sprintf('G_Factor_%dF_%s', factorNum, GF_bases{c});
        if ismember(colName, Conc_T_Rearrange_BDL.Properties.VariableNames)
            sumGFactor = sumGFactor + Conc_T_Rearrange_BDL.(colName);
        else
            warning('Column %s not found in table.', colName);
        end
    end
    validIdx = ~isnan(sumCompounds) & ~isnan(sumGFactor);
    x = sumCompounds(validIdx);
    y = sumGFactor(validIdx);
    scatter(x, y, 50, 'filled', 'MarkerFaceColor', pointColor)
    hold on; grid on
    xlabel('Campaign OM (µg/m³)', 'FontSize', 14)
    ylabel(sprintf('PMF OM (µg/m³)'), 'FontSize', 16)
    title(sprintf('PMF %dF Solution', factorNum), 'FontWeight', 'bold')
    if numel(x) > 1
        p = polyfit(x, y, 1);
        yfit = polyval(p, x);
        plot(x, yfit, '-', 'Color', lineColor, 'LineWidth', 2)
        [R, P] = corrcoef(x, y);
        r = R(1,2);
        pval = P(1,2);
        m = p(1);
        b = p(2);
        statsStr = sprintf('%dF Solution\nR = %.2f\np = %.2f\nm = %.2f\n', ...
            factorNum, r, pval, m);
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

nexttile(2)
ylabel('')
nexttile(3)
ylabel('')
nexttile(4)
ylabel('')
nexttile(2)
nexttile(1)
xlabel('')
xticklabels('')
ylim([0 5])
text(0.02, 0.95, 'a) Scripps Pier', 'Units', 'normalized', ...
    'FontSize', 14, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
nexttile(2)
xlabel('')
ylim([0 5])
yticklabels('')
xticklabels('')
nexttile(4)
xlabel('')
yticklabels('')
xticklabels('')
ylim([0 5])
nexttile(3)
xlabel('        ', 'FontSize', 14)
ylim([0 5])
yticklabels('')
xticklabels('')

for k = 1:8
    nexttile(k)
    grid off
    title('')
end

idx = Conc_T_Rearrange.Alcohol_Sum_ > 0 & ...
      Conc_T_Rearrange.Acid_Sum_ > 0 & ...
      Conc_T_Rearrange.Amine > 0 & ...
      Conc_T_Rearrange.Alkane > 0;

Conc_T_filtered = Conc_T_Rearrange(idx, :);
fprintf('Number of rows where all variables > 0: %d\n', height(Conc_T_filtered));

%% Figure S5
figure(3000)
tiledlayout(5, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
trajGroups = {1, 2, 3, 4, 5};
titles = {'ARMTRAJ58 = 1–5', 'ARMTRAJ58 = 1', 'ARMTRAJ58 = 2', ...
          'ARMTRAJ58 = 3', 'ARMTRAJ58 = 4', 'ARMTRAJ58 = 5'};
for i = 1:length(trajGroups)
    tileIndex = 2*i;
    nexttile(tileIndex);
    validTraj = ismember(Conc_T_Rearrange_BDL.ARMTRAJ58, trajGroups{i});
    T = Conc_T_Rearrange_BDL(validTraj, :);
    x = T.Alcohol_Sum_ + T.Alkane + T.Amine + T.Acid_Sum_ + T.Carbonyl;
    y = T.G_Factor_4F_Alcohol + T.G_Factor_4F_Alkane + ...
        T.G_Factor_4F_Amine + T.G_Factor_4F_Acid + T.G_Factor_4F_Carb;
    validIdx = ~isnan(x) & ~isnan(y);
    x = x(validIdx);
    y = y(validIdx);
    scatter(x, y, 25, 'k', 'filled');
    hold on;
    if numel(x) > 1
        p = polyfit(x, y, 1);
        yfit = polyval(p, x);
        plot(x, yfit, 'k-', 'LineWidth', 1.2);
        m = p(1);
        [r, pval] = corr(x, y, 'rows', 'complete');
    else
        m = NaN; r = NaN; pval = NaN;
    end
    xlabel('Total Compound Concentration (\mug/m^3)');
    ylabel('Total G\_Factor 4F');
    title(titles{i}, 'FontSize', 10);
    n = numel(x);
    textPosX = min(x) + 0.05*(max(x)-min(x));
    textPosY = max(y) - 0.05*(max(y)-min(y));
    statsText = sprintf('n=%d\nm=%.2f\nr=%.2f\np=%.3f', n, m, r, pval);
    text(textPosX, textPosY, statsText, 'FontSize', 9, 'VerticalAlignment', 'top', 'HorizontalAlignment', 'left');
    if i == 1
        text(textPosX, textPosY + 0.1*(max(y)-min(y)), '', ...
            'FontSize', 12, 'FontWeight', 'bold', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
    end
    grid on;
    box on;
end
