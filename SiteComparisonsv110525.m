%Author: Christian Pelayo
%Affiliation: Scripps Institution of Oceanography
%Purpose: Compare Mt. Soledad and Scripps Pier OFG and PMF
%Makes Figure 1, 2, and 6
%Makes Table 5 and 11
%Date Last Edited: 11/05/25

% Clear workspace
clear
clc
close all

% Read in Soledad data
cd 'D:\EPCAPE Correlations'
T_Conc = readtable('REALUCSDLibraryFTIRv102125 - -30highlow.csv');
TTraj = readtable('EPCAPE_trajectory_cluster_UTC_updated.csv');
T_APS = readtable('CombinedAPSData.csv');
MetT = readtable('EPCAPEAppendedMeteorology072324.csv');

% Filter and simplify table
condition1 = T_Conc.x3OFG == 1;          % x3OFG is 1
condition2 = T_Conc.Alkane > 0;          % Alkane is positive
condition3 = T_Conc.MaintenanceFlag == 0; % MaintenanceFlag is 0
condition4 = T_Conc.FilterMask == 1;         % FilterMask is 1
condition5 = T_Conc.volume > 3;
condition6 = T_Conc.HydrateMask041924 == 0;
combinedCondition = condition1 & condition3 & condition4 & condition5;
T_Conc = T_Conc(combinedCondition, :);

%Read in Met data and pull variables
MetTime = MetT.Time;
MetRH = MetT.Relative_Humidity;
MetTemp = MetT.Air_Temperature;
MetWS = MetT.Wind_Speed_Average;
Traj_Time = TTraj.DatetimeUTC;
Traj = TTraj.ARMTRAJSFC_FT;
APS_Time = T_APS.Datetime;
APS_Temp = T_APS.Temperature;

% Determine back-trajectory for each filter
TrajSegments = cell(length(T_Conc.Start), 1);
for i = 1:length(T_Conc.Start)
    idx = Traj_Time >= T_Conc.Start(i) & Traj_Time <= T_Conc.Stop(i);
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

% Read in PMF factors and add them to table
cd 'C:\PMF\100625SolAmmSub30\soln_094'
G_Table = readtable('G_FACTOR.TXT');
F_Table = readtable('F_FACTOR.TXT');
G_Array = table2array(G_Table);
F_Array = table2array(F_Table);
cd 'C:\PMF\100625SolAmmSub30'
fid = fopen('samples.txt', 'r');
samplenames = textscan(fid, '%s', 'Delimiter', '\n');
samplenames = samplenames{1};
[isMatch, idx] = ismember(samplenames, T_Conc.FilterID);
T_Conc =T_Conc(idx(isMatch), :);
T_Conc.G_Factor_1 = G_Array(:,1).*11.35;
T_Conc.G_Factor_2 = G_Array(:,2).*5.43;
T_Conc.G_Factor_3 = G_Array(:,3).*6.36;
T_Conc.G_Factor_4 = G_Array(:,4).*7.2;

% Load AMS data
cd 'D:\EPCAPE Correlations'
load('AMSJunkedRemoved091724.mat')
AMSPMF = readtable('_bboa_ - Sheet1.csv');
AMS_PMF_Time = AMSPMF.Time_UTC_;
AMS_PMF_BBOA = AMSPMF.x_bboa_;

% Add AMS values to table
numIntervals = height(T_Conc);
nanmedianValues = NaN(numIntervals, 1);
nanmeanValues = NaN(numIntervals, 1);
RHValues = NaN(numIntervals, 1);
TempValues = NaN(numIntervals, 1);
APSTempValues = NaN(numIntervals, 1);
WSValues = NaN(numIntervals, 1);
for i = 1:numIntervals
    startTime = T_Conc.Start(i);
    stopTime = T_Conc.Stop(i);
    intervalIndices = AMSTime >= startTime & AMSTime <= stopTime;
    relevantValues = AMSOrganicsMeanCVI(intervalIndices);
    intervalMetIndices = MetTime >= startTime & MetTime <= stopTime;
    RHloop = MetRH(intervalMetIndices);
    Temploop = MetTemp(intervalMetIndices);
    WSloop = MetWS(intervalMetIndices);
    nanmedianValues(i) = nanmedian(relevantValues);
    nanmeanValues(i) = nanmean(relevantValues);
    RHValues(i) = nanmedian(RHloop);
    TempValues(i) = nanmedian(Temploop);
    WSValues(i) = nanmedian(WSloop);
    intervalAPSIndices = APS_Time >= startTime & APS_Time <= stopTime;
    APSTempValues(i) = nanmedian(APS_Temp(intervalAPSIndices));
end
for i = 1:numIntervals
    % Get the Start and Stop times
    startTime = T_Conc.Start(i);
    stopTime = T_Conc.Stop(i);
    intervalIndices = AMS_PMF_Time >= startTime & AMS_PMF_Time <= stopTime;
    relevantValues = AMS_PMF_BBOA(intervalIndices);
    nanmedianAMSBBOA(i) = nanmedian(relevantValues);
end
T_Conc.nanmedianOrganics = nanmedianValues;
T_Conc.nanmeanOrganics = nanmeanValues;
T_Conc.RHValues = RHValues;
T_Conc.TempValues = TempValues;
T_Conc.APSTempValues = APSTempValues;
T_Conc.WSValues = WSValues;
T_Conc.BBOA = nanmedianAMSBBOA';

T_Sol = T_Conc;

%%
% Read in Pier data
cd 'D:\EPCAPE Correlations'
T_Conc = readtable('REALUCSDLibraryFTIRv102125 - -30highlow.csv');
TTraj = readtable('EPCAPE_trajectory_cluster_UTC_updated.csv');
ACSMPMFT = readtable('epcape_pmf.csv');
ACSM_PMF_Time = ACSMPMFT.t_series_utc + years(2000);
ACSM_PMF_SVOAA = ACSMPMFT.SVOOA;
ACSM_PMF_HOA = ACSMPMFT.HOA;
ACSM_PMF_MSA = ACSMPMFT.MSA;
ACSM_PMF_LVOOA = ACSMPMFT.LVOOA;
T_CPC_Ozone = readtable('Minute_Mean_CPC_Ozone_021725.csv');
Ozone_Time = T_CPC_Ozone.Time_1;
Ozone = T_CPC_Ozone.Ozone_Concentration;
CPC_CN = T_CPC_Ozone.CPC_CN;
CPC_Maintenance_Flag = T_CPC_Ozone.CPC_Maintenance_Flag;
CPC_CN(CPC_Maintenance_Flag ~=0) = NaN;

%Filter and simplify table
condition1 = T_Conc.x3OFG == 1;          % x3OFG is 1
condition2 = T_Conc.Alkane > 0;          % Alkane is positive
condition3 = T_Conc.MaintenanceFlag == 0; % MaintenanceFlag is 0
condition4 = T_Conc.FilterMask == 4;         % FilterMask is 1
condition5 = T_Conc.volume > 3;
condition6 = T_Conc.HydrateMask041924 == 0;
combinedCondition = condition1 & condition3 & condition4 & condition5 ;
T_Conc = T_Conc(combinedCondition, :);

%Read in Pier Met and ARMTRAJ data
MetT = readtable('PierAOS012725_Modified.csv');
MetTime = MetT.Datetime;
Wind_Speed = MetT.WindSpeed;
MetTemp = MetT.Temperature;
MetRH = MetT.RelativeHumidity;
IndoorT = readtable('PierUHSAS021125.csv');
IndoorTime = IndoorT.Datetime;
IndoorTemp = IndoorT.UHSASUnitTemperature;
Traj_Time = TTraj.DatetimeUTC;
Traj = TTraj.ARMTRAJSFC;
TrajSegments = cell(length(T_Conc.Start), 1);

% Determine back-trajectory for each filter
for i = 1:length(T_Conc.Start)
    idx = Traj_Time >= T_Conc.Start(i) & Traj_Time <= T_Conc.Stop(i);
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
T_Conc.ARMTRAJ = ARMTRAJ58;

% Read in Pier PMF
cd 'C:\PMF\100625PierAmmSub30v2\soln_094'
G_Table = readtable('G_FACTOR.TXT');
F_Table = readtable('F_FACTOR.TXT');
G_Array = table2array(G_Table);
F_Array = table2array(F_Table);
cd 'C:\PMF\100625PierAmmSub30v2'
fid = fopen('samples.txt', 'r');
samplenames = textscan(fid, '%s', 'Delimiter', '\n');
samplenames = samplenames{1};

% Add Pier PMF to table
[isMatch, idx] = ismember(samplenames, T_Conc.FilterID);
T_Conc =T_Conc(idx(isMatch), :);
T_Conc.G_Factor_1 = G_Array(:,2).*8.18; 
T_Conc.G_Factor_2 = G_Array(:,4).*4.32;
T_Conc.G_Factor_3 = G_Array(:,1).*5.49;
T_Conc.G_Factor_4 = G_Array(:,3).*8.33;

% Read in ACSM data and add to table
cd 'D:\EPCAPE Correlations'
load('EPCAPE_ACSM_CE_Junk_Removed.mat')
numIntervals = height(T_Conc);
nanmedianValues = NaN(numIntervals, 1);
nanmeanValues = NaN(numIntervals, 1);
RHValues = NaN(numIntervals, 1);
TempValues = NaN(numIntervals, 1);
IndoorTempValues = NaN(numIntervals, 1);
WSValues = NaN(numIntervals, 1);
ACSMChloride = NaN(numIntervals, 1);
ACSMAmmonium = NaN(numIntervals, 1);
ACSMNitrate = NaN(numIntervals, 1);
ACSMSulfate = NaN(numIntervals, 1);
for i = 1:numIntervals
    startTime = T_Conc.Start(i);
    stopTime = T_Conc.Stop(i);
    intervalIndices = ACSMTime >= startTime & ACSMTime <= stopTime;
    relevantValues = ACSMOrganicsJunkRemoved(intervalIndices);
    ACSMChlorideLoop = ACSMChlorideJunkRemoved(intervalIndices);
    ACSMNitrateLoop = ACSMNitrateJunkRemoved(intervalIndices);
    ACSMAmmoniumLoop = ACSMAmmoniumJunkRemoved(intervalIndices);
    ACSMSulfateLoop = ACSMSulfateJunkRemoved(intervalIndices);
    intervalMetIndices = MetTime >= startTime & MetTime <= stopTime;
    RHloop = MetRH(intervalMetIndices);
    Temploop = MetTemp(intervalMetIndices);
    WSloop = Wind_Speed(intervalMetIndices);
    nanmedianValues(i) = nanmedian(relevantValues);
    nanmeanValues(i) = nanmean(relevantValues);
    RHValues(i) = nanmedian(RHloop);
    TempValues(i) = nanmedian(Temploop);
    WSValues(i) = nanmedian(WSloop);
    ACSMChloride(i) = nanmedian(ACSMChlorideLoop);
    ACSMNitrate(i) = nanmedian(ACSMNitrateLoop);
    ACSMAmmonium(i) = nanmedian(ACSMAmmoniumLoop);
    ACSMSulfate(i) = nanmedian(ACSMSulfateLoop);
    intervalIndoorIndices = IndoorTime >= startTime & IndoorTime <= stopTime;
    Indoorloop = IndoorTemp(intervalIndoorIndices);
    IndoorTempValues(i) = nanmedian(Indoorloop);
end

CPCValues = [];
OzoneValues = [];

% Add CPC and ozone values to table
for i = 1:numIntervals
    startTime = T_Conc.Start(i);
    stopTime = T_Conc.Stop(i);
    intervalIndices = Ozone_Time >= startTime & Ozone_Time <= stopTime;
    relevantValues1 = Ozone(intervalIndices);
    relevantValues2 = CPC_CN(intervalIndices);
    OzoneValues(i) = nanmedian(relevantValues1);
    CPCValues(i) = nanmedian(relevantValues2);

end
T_Conc.nanmedianOrganics = nanmedianValues;
T_Conc.nanmeanOrganics = nanmeanValues;
T_Conc.RHValues = RHValues;
T_Conc.TempValues = TempValues;
T_Conc.IndoorTempValues = IndoorTempValues;
T_Conc.WindSpeed = WSValues;
T_Conc.ACSMChloride = ACSMChloride;
T_Conc.ACSMNitrate = ACSMNitrate;
T_Conc.ACSMAmmonium = ACSMAmmonium;
T_Conc.ACSMSulfate = ACSMSulfate;
T_Conc.CPC = CPCValues';
T_Conc.Ozone = OzoneValues';

% Add Pier NR PMF to table
SVOOAValues = NaN(numIntervals, 1);
HOAValues = NaN(numIntervals, 1);
MSAValues = NaN(numIntervals, 1);
LVOOAValues = NaN(numIntervals, 1);
for i = 1:numIntervals
    startTime = T_Conc.Start(i);
    stopTime = T_Conc.Stop(i);
    intervalIndices = ACSM_PMF_Time >= startTime & ACSM_PMF_Time <= stopTime;
    SVOOAloop = ACSM_PMF_SVOAA(intervalIndices);
    HOAloop = ACSM_PMF_HOA(intervalIndices);
    MSAloop = ACSM_PMF_MSA(intervalIndices);
    LVOOAloop = ACSM_PMF_LVOOA(intervalIndices);
    SVOOAValues(i) = nanmedian(SVOOAloop);
    HOAValues(i) = nanmedian(HOAloop);
    MSAValues(i) = nanmedian(MSAloop);
    LVOOAValues(i) = nanmedian(LVOOAloop);
end
T_Conc.SVOOA = SVOOAValues;
T_Conc.HOA = HOAValues;
T_Conc.MSA = MSAValues;
T_Conc.LVOOA = LVOOAValues;

% Read in Pier SP2 and add to table
load('SP2rBCAppended072224.mat')
rBC_datetime = datetime(rBC_time, 'ConvertFrom', 'datenum');
rBCValues = NaN(numIntervals, 1);
for i = 1:numIntervals
    startTime = T_Conc.Start(i);
    stopTime = T_Conc.Stop(i);
    intervalIndices = rBC_datetime >= startTime & rBC_datetime <= stopTime;
    rBCloop = rBC_mass(intervalIndices);
    rBCValues(i) = nanmedian(rBCloop);
end
T_Conc.rBC = rBCValues;
T_Pier = T_Conc;

% Sort both tables by the 'Start' datetime
T_Sol = sortrows(T_Sol, 'Start');
T_Pier = sortrows(T_Pier, 'Start');
%%
% Define colors
customColors = [255/255 0       255/255;   % Magenta
                0       0       255/255;   % Blue
                255/255 128/255 0;         % Orange
                0       1       0;         % Green
                0       128/255 128/255];  % Teal
colorByPair = repelem(customColors, 2, 1);  % 10x3

customColorsNew = [0,    0,    0.5;    % G_Factor_1 - Dark Blue
                   0,    0.75, 1;      % G_Factor_3 - Bright Cyan
                   1,    0.08, 0.58;   % Hot Pink
                   0.5,  0,    0.13];  % Dark Red

%% Figure 2
% Convert 'Start' datetime to dates (remove time part)
solDates = dateshift(T_Sol.Start, 'start', 'day');
pierDates = dateshift(T_Pier.Start, 'start', 'day');

% Find common dates in both
[commonDates, idxSol, idxPier] = intersect(solDates, pierDates);

% Subset the tables to matching dates
T_Sol_matched = T_Sol(idxSol, :);
T_Pier_matched = T_Pier(idxPier, :);

% Extract OMsum
x = T_Sol_matched.OMsum;
y = T_Pier_matched.OMsum;
validIdx = ~(isnan(x) | isnan(y)) & x >= 0.01 & y >= 0.01;

x_valid = x(validIdx);
y_valid = y(validIdx);

% Plot
figure('Position',[25 25 400 400]);
hold on; box on; grid on;
scatter(x, y, 80, 'filled', ...
    'MarkerFaceAlpha', 0.3, ...
    'MarkerEdgeAlpha', 0.3, ...
    'MarkerFaceColor', [0, 0, 0]);

% Line of best fit
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', [0, 0, 0], 'LineWidth', 2);

% Correlation stats
[R, P] = corrcoef(x, y);
rval = round(R(1,2), 2);
pval = round(P(1,2), 3);
n = length(x);

% Labels and title
xlabel('Mt. Soledad NV OM (µg/m^3)', 'fontsize', 16);
ylabel('Scripps Pier NV OM (µg/m^3)', 'fontsize', 16);

legend('', sprintf('r = %.2f', rval), ...
    'FontSize', 16, 'Box', 'off', 'Location', 'northwest');
ylim([0 5])
xlim([0 5])
ax = gca;              % get current axes
ax.XTick = 0:1:5;      % set x-axis ticks
ax.YTick = 0:1:5;      % set y-axis ticks (adjust as needed)
ax.XAxis.FontSize = 16; % x-axis tick label font size
ax.YAxis.FontSize = 16; % y-axis tick label font size

%% Figure 1
% Create figure and tiled layout
figure('Position',[40 40 500 450])
t = tiledlayout(1, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

meanVars = {'Alcohol_Sum_', 'Alkane', 'Amine', 'Acid_Sum_', 'Carbonyl'};

% Insert NaN row every 3rd position for spacing
n = size(colorByPair, 1);
colorByPairWithNaN = NaN(n + floor(n/2), 3);
colorByPairWithNaN(1:3:end-2, :) = colorByPair(1:2:end, :);
colorByPairWithNaN(2:3:end-1, :) = colorByPair(2:2:end, :);

% Compute means and standard deviations from raw data
solMean = mean(T_Sol{:, meanVars}, 1, 'omitnan');
pierMean = mean(T_Pier{:, meanVars}, 1, 'omitnan');
solStd = std(T_Sol{:, meanVars}, 0, 1, 'omitnan');   % std across rows
pierStd = std(T_Pier{:, meanVars}, 0, 1, 'omitnan');

% Format absolute data matrix with NaN spacers
nPairs = numel(solMean);
dataMatrix = NaN(1, nPairs * 3);
errorMatrix = NaN(1, nPairs * 3);
dataMatrix(1:3:end) = solMean;
dataMatrix(2:3:end) = pierMean;
errorMatrix(1:3:end) = solStd;
errorMatrix(2:3:end) = pierStd;

% Normalize to percent by each sample's sum
solData = T_Sol{:, meanVars};
pierData = T_Pier{:, meanVars};

% Row-wise sums for normalization, avoid dividing by zero
rowSumsSol = sum(solData, 2, 'omitnan');
rowSumsSol(rowSumsSol == 0) = NaN;
rowSumsPier = sum(pierData, 2, 'omitnan');
rowSumsPier(rowSumsPier == 0) = NaN;

solDataPercent = 100 * solData ./ rowSumsSol;
pierDataPercent = 100 * pierData ./ rowSumsPier;

solMeanNorm = mean(solDataPercent, 1, 'omitnan');
pierMeanNorm = mean(pierDataPercent, 1, 'omitnan');
solStdNorm = std(solDataPercent, 0, 1, 'omitnan');
pierStdNorm = std(pierDataPercent, 0, 1, 'omitnan');

% Format normalized data matrix with NaN spacers
dataMatrixNorm = NaN(1, nPairs * 3);
errorMatrixNorm = NaN(1, nPairs * 3);
dataMatrixNorm(1:3:end) = solMeanNorm;
dataMatrixNorm(2:3:end) = pierMeanNorm;
errorMatrixNorm(1:3:end) = solStdNorm;
errorMatrixNorm(2:3:end) = pierStdNorm;

% Prepare PMF factor variables
pmfVars = {'G_Factor_1', 'G_Factor_2', 'G_Factor_3', 'G_Factor_4'};

% Absolute means and std dev for PMF factors
solDataG = T_Sol{:, pmfVars};
pierDataG = T_Pier{:, pmfVars};

solMeanG = mean(solDataG, 1, 'omitnan');
pierMeanG = mean(pierDataG, 1, 'omitnan');
solStdG = std(solDataG, 0, 1, 'omitnan');
pierStdG = std(pierDataG, 0, 1, 'omitnan');

nPairsG = numel(solMeanG);

dataMatrixG = NaN(1, nPairsG * 3);
errorMatrixG = NaN(1, nPairsG * 3);
dataMatrixG(1:3:end) = solMeanG;
dataMatrixG(2:3:end) = pierMeanG;
errorMatrixG(1:3:end) = solStdG;
errorMatrixG(2:3:end) = pierStdG;

% Normalize PMF factors row-wise before averaging
rowSumsSolG = sum(solDataG, 2, 'omitnan');
rowSumsSolG(rowSumsSolG == 0) = NaN;
rowSumsPierG = sum(pierDataG, 2, 'omitnan');
rowSumsPierG(rowSumsPierG == 0) = NaN;

solDataGPercent = 100 * solDataG ./ rowSumsSolG;
pierDataGPercent = 100 * pierDataG ./ rowSumsPierG;

solMeanGNorm = mean(solDataGPercent, 1, 'omitnan');
pierMeanGNorm = mean(pierDataGPercent, 1, 'omitnan');
solStdGNorm = std(solDataGPercent, 0, 1, 'omitnan');
pierStdGNorm = std(pierDataGPercent, 0, 1, 'omitnan');

dataMatrixGNorm = NaN(1, nPairsG * 3);
errorMatrixGNorm = NaN(1, nPairsG * 3);
dataMatrixGNorm(1:3:end) = solMeanGNorm;
dataMatrixGNorm(2:3:end) = pierMeanGNorm;
errorMatrixGNorm(1:3:end) = solStdGNorm;
errorMatrixGNorm(2:3:end) = pierStdGNorm;

% === Plot 1: Absolute Mass Concentration ===
nexttile(1)
x = 1:numel(dataMatrix);
b = bar(x, dataMatrix, 'FaceColor', 'flat', 'BarWidth', 1);
b.CData = colorByPairWithNaN;
hold on

% Horizontal white stripes
stripeBars = 2:3:numel(dataMatrix);
stripeColor = [1 1 1];
stripeLineWidth = 2;
stripeSpacing = 0.03;
margin = 0.01;

for i = stripeBars
    if ~isnan(dataMatrix(i))
        xCenter = x(i);
        barHeight = dataMatrix(i);
        barLeft = xCenter - 0.5;
        barRight = xCenter + 0.5;
        yStripes = margin:stripeSpacing:(barHeight - margin);
        for ys = yStripes
            plot([barLeft barRight], [ys ys], 'Color', stripeColor, 'LineWidth', stripeLineWidth);
        end
    end
end

% Error bars
valid = ~isnan(dataMatrix);
errorbar(x(valid), dataMatrix(valid), errorMatrix(valid), 'k.', 'LineWidth', 1.2);

hold off

xticks(x)
xticklabels([])
ylabel('NV OFG OM (µg/m^3)', 'FontSize', 14)
%title('                                                                         <1 µm Site Comparison OFG', 'FontSize', 14)
xlim([0.5, 14.5])
ylim([0 0.8])
box on
%grid on

% Add group legend
hold on
soledadColor = colorByPairWithNaN(1, :);
pierColor = colorByPairWithNaN(2, :);
hLegendGroup(1) = bar(NaN, NaN, 'FaceColor', soledadColor, 'EdgeColor', 'none');
hLegendGroup(2) = bar(NaN, NaN, 'FaceColor', pierColor, 'EdgeColor', 'w', 'LineWidth', 1.5);
%legend(hLegendGroup, {'Mt. Soledad', 'Scripps Pier'}, 'Box', 'off', 'FontSize', 10, 'Location', 'northeast');
hold off

% Category legend
hold on
legendLabels = {'Alkane', 'Alcohol', 'Amine', 'Acid', 'Carbonyl'};
hLegend = gobjects(length(legendLabels), 1);
for i = 1:length(legendLabels)
    hLegend(i) = bar(NaN, NaN, 'FaceColor', customColors(i,:), 'EdgeColor', 'none');
end
legend(hLegend, legendLabels, 'Location', 'northeast', 'Box', 'off', 'FontSize', 12);
hold off

% nexttile(2)
% x = 1:numel(dataMatrixNorm);
% b = bar(x, dataMatrixNorm, 'FaceColor', 'flat', 'BarWidth', 1);
% b.CData = colorByPairWithNaN;
% hold on
% 
% stripeBars = 2:3:numel(dataMatrixNorm);
% stripeSpacing = 3;
% 
% for i = stripeBars
%     if ~isnan(dataMatrixNorm(i))
%         xCenter = x(i);
%         barHeight = dataMatrixNorm(i);
%         barLeft = xCenter - 0.5;
%         barRight = xCenter + 0.5;
%         yStripes = margin:stripeSpacing:(barHeight - margin);
%         for ys = yStripes
%             plot([barLeft barRight], [ys ys], 'Color', stripeColor, 'LineWidth', stripeLineWidth);
%         end
%     end
% end
% 
% % Error bars
% validNorm = ~isnan(dataMatrixNorm);
% errorbar(x(validNorm), dataMatrixNorm(validNorm), errorMatrixNorm(validNorm), 'k.', 'LineWidth', 1.2);
% 
% hold off
% 
% xticks(x)
% xticklabels([])
% ylabel('Mass Fraction (%)', 'FontSize', 14)
% xlim([0.5, 14.5])
% ylim([0 60])
% box on
% %grid on
% 
% % Category legend
% hold on
% legendLabels = {'Alkane', 'Alcohol', 'Amine', 'Acid', 'Carbonyl'};
% hLegend = gobjects(length(legendLabels), 1);
% for i = 1:length(legendLabels)
%     hLegend(i) = bar(NaN, NaN, 'FaceColor', customColors(i,:), 'EdgeColor', 'none');
% end
% legend(hLegend, legendLabels, 'Location', 'northeast', 'Box', 'off', 'FontSize', 12);
% hold off
% 
% % X-axis labels for chemical group plots
% x = 1:numel(dataMatrix);
% nGroups = numel(x) / 3;
% xtickLabels = repmat({'Mt. Soledad', 'Scripps Pier', ''}, 1, nGroups);

nexttile(1)
xticks(x);
%xticklabels(xtickLabels);
ax = gca;
ax.XAxis.FontSize = 10;
xtickangle(45);


% X-axis labels for PMF plots
xG = 1:numel(dataMatrix);
nGroupsG = numel(xG) / 3;
xtickLabelsG = repmat({'Mt. Soledad', 'Scripps Pier', ''}, 1, nGroupsG);

% nexttile(2)
% xticks(xG);
% xticklabels(xtickLabelsG);
% ax = gca;
% ax.XAxis.FontSize = 10;
% xtickangle(45);


%% Table S5
% Define variable names
disp('Soledad')
vars = {'Alcohol_Sum_', 'Alkane', 'Amine', 'Acid_Sum_', 'Carbonyl'};

% Calculate nanmean and nanstd for each variable
meanVals = nan(1, numel(vars));
stdVals  = nan(1, numel(vars));

for i = 1:numel(vars)
    meanVals(i) = nanmean(T_Sol.(vars{i}));
    stdVals(i)  = nanstd(T_Sol.(vars{i}));
end

% Normalize to percent (sum = 100)
meanPercent = (meanVals ./ nansum(meanVals)) * 100;
stdPercent  = (stdVals ./ nansum(stdVals)) * 100;

% Create cell array with mean ± std (2 sig figs)
CombinedCell = cell(1, numel(vars));
for i = 1:numel(vars)
    CombinedCell{i} = sprintf('%.2g ± %.2g', meanPercent(i), stdPercent(i));
end

% Display cell array
disp(CombinedCell);


%% Table S5
disp('Pier')
% Define variable names
vars = {'Alcohol_Sum_', 'Alkane', 'Amine', 'Acid_Sum_', 'Carbonyl'};

% Calculate nanmean and nanstd for each variable
meanVals = nan(1, numel(vars));
stdVals  = nan(1, numel(vars));

for i = 1:numel(vars)
    meanVals(i) = nanmean(T_Pier.(vars{i}));
    stdVals(i)  = nanstd(T_Pier.(vars{i}));
end

% Normalize to percent (sum = 100)
meanPercent = (meanVals ./ nansum(meanVals)) * 100;
stdPercent  = (stdVals ./ nansum(stdVals)) * 100;

% Create cell array with mean ± std (2 sig figs)
CombinedCell = cell(1, numel(vars));
for i = 1:numel(vars)
    CombinedCell{i} = sprintf('%.2g ± %.2g', meanPercent(i), stdPercent(i));
end

% Display cell array
disp(CombinedCell);

%%
Piernanmean = nanmean(T_Pier.OMsum)
Solnanmean = nanmean(T_Sol.OMsum)

%% Former Table SX
% Table variables to test
vars = {'Alcohol_Sum_', 'Alkane', 'Amine', 'Acid_Sum_', 'Carbonyl'};

% Preallocate results
pValues = zeros(1,numel(vars));
tStats  = zeros(1,numel(vars));

fprintf('Unpaired t-test results between T_Sol and T_Pier:\n\n');
for i = 1:numel(vars)
    data1 = T_Sol.(vars{i});
    data2 = T_Pier.(vars{i});
    
    % Remove NaNs if any
    data1 = data1(~isnan(data1));
    data2 = data2(~isnan(data2));
    
    % Unpaired t-test
    [h,p,ci,stats] = ttest2(data1, data2);
    
    pValues(i) = p;
    tStats(i)  = stats.tstat;
    
    % Display
    if h == 0
        fprintf('%s: Not significantly different (p = %.4f)\n', vars{i}, p);
    else
        fprintf('%s: Significantly different (p = %.4f)\n', vars{i}, p);
    end
end


%% Table S11
x = T_Sol.OMsum;
y = T_Sol.nanmeanOrganics;

% Set values <0.01 to NaN
x(x < 0.01) = NaN;
y(y < 0.01) = NaN;

% Remove NaN pairs
validIdx = ~isnan(x) & ~isnan(y);
x = x(validIdx);
y = y(validIdx);
n = length(y); % number of data points

% --- Normal fit ---
p_normal = polyfit(x, y, 1);
yfit_normal = polyval(p_normal, x);
rss_normal = sum((y - yfit_normal).^2);
k_normal = 2; % slope + intercept
AIC_normal = n*log(rss_normal/n) + 2*k_normal;

% --- Forced intercept fit (b = 1) ---
b_forced = 1.3;
m_forced = sum(x .* (y - b_forced)) / sum(x.^2);
yfit_forced = m_forced*x + b_forced;
rss_forced = sum((y - yfit_forced).^2);
k_forced = 1; % only slope
AIC_forced = n*log(rss_forced/n) + 2*k_forced;

deltaAIC = AIC_forced - AIC_normal;

fprintf('AMS:\n Normal AIC = %.2f, Forced AIC = %.2f, ΔAIC = %.2f\n', ...
    AIC_normal, AIC_forced, deltaAIC);

% ACSM (T_Pier)
x = T_Pier.OMsum;
y = T_Pier.nanmeanOrganics;

x(x < 0.01) = NaN;
y(y < 0.01) = NaN;

validIdx = ~isnan(x) & ~isnan(y);
x = x(validIdx);
y = y(validIdx);
n = length(y);

% --- Normal fit ---
p_normal = polyfit(x, y, 1);
yfit_normal = polyval(p_normal, x);
rss_normal = sum((y - yfit_normal).^2);
k_normal = 2;
AIC_normal = n*log(rss_normal/n) + 2*k_normal;

% --- Forced intercept fit (b = 1) ---
%b_forced = 0.6;
m_forced = sum(x .* (y - b_forced)) / sum(x.^2);
yfit_forced = m_forced*x + b_forced;
rss_forced = sum((y - yfit_forced).^2);
k_forced = 1;
AIC_forced = n*log(rss_forced/n) + 2*k_forced;

deltaAIC = AIC_forced - AIC_normal;

fprintf('ACSM:\n Normal AIC = %.2f, Forced AIC = %.2f, ΔAIC = %.2f\n', ...
    AIC_normal, AIC_forced, deltaAIC);

%% Figure 6
figure()
x = T_Sol.OMsum;
y = T_Sol.nanmeanOrganics;

% Set values <0.01 to NaN
x(x < 0.01) = NaN;
y(y < 0.01) = NaN;

% Remove NaN pairs
validIdx = ~isnan(x) & ~isnan(y);
x = x(validIdx);
y = y(validIdx);

% Fixed y-intercept
b = 1.3;

% Solve slope with fixed intercept (least-squares)
m = sum(x .* (y - b)) / sum(x.^2);
yfit = m * x + b;

% Plot red transparent markers
figure;
scatter(x, y, 50, 'r', 'filled', 'MarkerFaceAlpha', 0.2); 
hold on;

% Plot line with fixed intercept
plot(x, yfit, 'r-', 'LineWidth', 2);

% Recalculate correlation relative to forced-intercept line
residuals = y - yfit;
r2 = 1 - sum(residuals.^2)/sum((y - mean(y)).^2);
r = sign(m) * sqrt(r2);

% Calculate p-value for slope (optional, using original x and y)
[~, pval] = corr(x, y, 'Rows','complete');

% Round values for display
r_2sf = round(r, 1 - floor(log10(abs(r))));
m_2sf = round(m, 1 - floor(log10(abs(m))));
b_2sf = b;  % fixed intercept
n = numel(x);  % sample size

% Add text in top-right
xpos = 0.95;  
ypos = 0.95;  
text(xpos, ypos, sprintf('AMS\nr = %.2g\nm = %.2g\nn = %d', r_2sf, m_2sf, n), ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'top', ...
    'FontSize', 16, 'Color', 'r');


x = T_Pier.OMsum;
y = T_Pier.nanmeanOrganics;

% Set values <0.01 to NaN
x(x < 0.01) = NaN;
y(y < 0.01) = NaN;

% Remove NaN pairs
validIdx = ~isnan(x) & ~isnan(y);
x = x(validIdx);
y = y(validIdx);

% Solve slope with fixed intercept
m = sum(x .* (y - b)) / sum(x.^2);
yfit = m * x + b;

% Plot blue transparent markers
scatter(x, y, 50, 'b', 'filled', 'MarkerFaceAlpha', 0.2); 

% Plot line with fixed intercept
plot(x, yfit, 'b-', 'LineWidth', 2);

% Recalculate correlation relative to forced-intercept line
residuals = y - yfit;
r2 = 1 - sum(residuals.^2)/sum((y - mean(y)).^2);
r = sign(m) * sqrt(r2);

% Calculate p-value for slope (optional)
[~, pval] = corr(x, y, 'Rows','complete');

% Round values for display
r_2sf = round(r, 1 - floor(log10(abs(r))));
m_2sf = round(m, 1 - floor(log10(abs(m))));
b_2sf = b;
n = numel(x);  % sample size

% Add text in bottom-right
xpos = 0.95;  
ypos = 0.05;  
text(xpos, ypos, sprintf('ACSM\nr = %.2g\nm = %.2g\nn = %d', r_2sf, m_2sf, n), ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'bottom', ...
    'FontSize', 16, 'Color', 'b');

% Final plot settings
xlabel('NV OM (μg/m^3)','fontsize',16);
ylabel('NR OM (μg/m^3)','fontsize',16);
grid on;
box on;
xlim([0 10.2]);
ylim([0 10.2]);

%%
% Calculate nanmean of G_Factor_1 to G_Factor_4
meanVals = nanmean([T_Pier.G_Factor_1, ...
                    T_Pier.G_Factor_2, ...
                    T_Pier.G_Factor_3, ...
                    T_Pier.G_Factor_4]);

% Display the results
disp('Nanmean of G_Factor_1 to G_Factor_4:');
disp(meanVals);
