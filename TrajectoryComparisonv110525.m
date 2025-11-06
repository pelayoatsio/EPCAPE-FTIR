%Author: Christian Pelayo
%Affiliation: Scripps Institution of Oceanography
%Purpose: Compare NV OFG and PMF by back-trajectory
%Makes Figure 4, Table S6, Table S7, Table S8, Table S9
%Date Last Edited: 11/05/25
clear
clc
close all

cd 'D:\EPCAPE Correlations'

T_Conc = readtable('FTIRLibraryReuploadConc072924 - UCSDLibraryUploadBDL=0KeepUnidAlc1AcidSTDRep073024.csv');
T_Conc = readtable('UCSDLibraryFTIRv102125 - -30highlow.csv');
TTraj = readtable('EPCAPE_trajectory_cluster_UTC_updated.csv');
T_APS = readtable('CombinedAPSData.csv');

condition1 = T_Conc.x3OFG == 1;          % x3OFG is 1
condition2 = T_Conc.Alkane > 0;          % Alkane is positive
condition3 = T_Conc.MaintenanceFlag == 0; % MaintenanceFlag is 0
condition4 = T_Conc.FilterMask == 1;         % FilterMask is 1
condition5 = T_Conc.volume > 3;
condition6 = T_Conc.HydrateMask041924 == 0;

combinedCondition = condition1 & condition3 & condition4 & condition5;
T_Conc = T_Conc(combinedCondition, :);

MetT = readtable('EPCAPEAppendedMeteorology072324.csv');
MetTime = MetT.Time;
MetRH = MetT.Relative_Humidity;
MetTemp = MetT.Air_Temperature;
MetWS = MetT.Wind_Speed_Average;
Traj_Time = TTraj.DatetimeUTC;
Traj = TTraj.ARMTRAJSFC;
APS_Time = T_APS.Datetime;
APS_Temp = T_APS.Temperature;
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

cd 'C:\PMF\100625SolAmmSub30\soln_094'
G_Table = readtable('G_FACTOR.TXT');
F_Table = readtable('F_FACTOR.TXT');
G_Array = table2array(G_Table);
F_Array = table2array(F_Table);

cd 'C:\PMF\090825PM1Sol'
fid = fopen('samples.txt', 'r');
samplenames = textscan(fid, '%s', 'Delimiter', '\n');
samplenames = samplenames{1};

[isMatch, idx] = ismember(samplenames, T_Conc.FilterID);
T_Conc =T_Conc(idx(isMatch), :);
T_Conc.G_Factor_1 = G_Array(:,1).*11.5;%.*T_Conc.volume/13.8;
T_Conc.G_Factor_2 = G_Array(:,2).*5.43;%.*T_Conc.volume/13.8;
T_Conc.G_Factor_3 = G_Array(:,3).*6.36;%.*T_Conc.volume/13.8;
T_Conc.G_Factor_4 = G_Array(:,4).*5.2;%.*T_Conc.volume/13.8;

% Extract the relevant columns
G_Factors = T_Conc{:, {'G_Factor_1', 'G_Factor_2', 'G_Factor_3', 'G_Factor_4'}};

% Calculate the mean of each factor, ignoring NaNs
mean_vals = nanmean(G_Factors, 1);

% Convert to percent of total mean sum
percent_vals = 100 * mean_vals / sum(mean_vals);

% Display as percentages
disp('Mean G_Factors as percentages:');
disp(percent_vals);

cd 'D:\EPCAPE Correlations'
load('AMSJunkedRemoved091724.mat')

AMSPMF = readtable('_bboa_ - Sheet1.csv');
AMS_PMF_Time = AMSPMF.Time_UTC_;
AMS_PMF_BBOA = AMSPMF.x_bboa_;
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


cd 'D:\EPCAPE Correlations'

TTraj = readtable('EPCAPE_trajectory_cluster_UTC_updated.csv');
Start = T_Conc.Start;
Stop = T_Conc.Stop;

Traj_Time = TTraj.DatetimeUTC;
Traj = TTraj.ARMTRAJSFC_FT;

% Initialize the cell array to store results
TrajSegments = cell(length(Start), 1);

% Loop through each Start and Stop interval
for i = 1:length(Start)
    % Find the indices where Traj_Time is between Start(i) and Stop(i)
    idx = Traj_Time >= Start(i) & Traj_Time <= Stop(i);
    
    % Store the corresponding Traj values in the cell array
    TrajSegments{i} = Traj(idx);
end

% Initialize ARMTRAJ58 with NaNs
ARMTRAJ58 = NaN(size(TrajSegments));

% Loop through each cell in TrajSegments
for i = 1:length(TrajSegments)
    % Get the values in the current cell
    values = TrajSegments{i};
    
    % Check if there are at least 8 values in the cell
    if numel(values) >= 8
        % Count occurrences of each unique value
        [uniqueValues, ~, idx] = unique(values);
        counts = accumarray(idx, 1);
        
        % Check if any value appears at least 5 times
        matchIdx = counts >= 5;
        if any(matchIdx)
            % If there is a value that appears 5 or more times, set it in ARMTRAJ58
            ARMTRAJ58(i) = uniqueValues(matchIdx);
        end
    end
    % If there are fewer than 8 values, leave as NaN
end
% 
T_Traj1 = T_Conc(ARMTRAJ58 == 1, :);
T_Traj2 = T_Conc(ARMTRAJ58 == 2, :);
T_Traj3 = T_Conc(ARMTRAJ58 == 3, :);
T_Traj4 = T_Conc(ARMTRAJ58 == 4, :);
T_Traj5 = T_Conc(ARMTRAJ58 == 5, :);

T_Sol = T_Conc;

%% Pier
cd 'D:\EPCAPE Correlations'

T_Conc = readtable('UCSDLibraryFTIRv102125 - -30highlow.csv');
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

condition1 = T_Conc.x3OFG == 1;          
condition2 = T_Conc.Alkane > 0;          
condition3 = T_Conc.MaintenanceFlag == 0; 
condition4 = T_Conc.FilterMask == 4;         
condition5 = T_Conc.volume > 3;
condition6 = T_Conc.HydrateMask041924 == 0;
combinedCondition = condition1 & condition3 & condition4 & condition5;
T_Conc = T_Conc(combinedCondition, :);

MetT = readtable('PierAOS012725_Modified.csv');
MetTime = MetT.Datetime;
Wind_Speed = MetT.WindSpeed;
MetTemp = MetT.Temperature;
MetRH = MetT.RelativeHumidity;
IndoorT = readtable('PierUHSAS021125.csv');
IndoorTime = IndoorT.Datetime;
IndoorTemp = IndoorT.UHSASUnitTemperature;

cd 'C:\PMF\100625PierAmmSub30v2\soln_094'
G_Table = readtable('G_FACTOR.TXT');
F_Table = readtable('F_FACTOR.TXT');
G_Array = table2array(G_Table);
F_Array = table2array(F_Table);
cd 'C:\PMF\100625PierAmmSub30v2'
fid = fopen('samples.txt', 'r');
samplenames = textscan(fid, '%s', 'Delimiter', '\n');
samplenames = samplenames{1};
[isMatch, idx] = ismember(samplenames, T_Conc.FilterID);

T_Conc =T_Conc(idx(isMatch), :);
T_Conc.G_Factor_3 = G_Array(:,1).*5.49;
T_Conc.G_Factor_1 = G_Array(:,2).*8.18;
T_Conc.G_Factor_4 = G_Array(:,3).*8.33;
T_Conc.G_Factor_2 = G_Array(:,4).*4.32;

Traj_Time = TTraj.DatetimeUTC;
Traj = TTraj.ARMTRAJSFC;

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

T_Conc.ARMTRAJ = ARMTRAJ58;
T_Traj1P = T_Conc(ARMTRAJ58 == 1, :);
T_Traj2P = T_Conc(ARMTRAJ58 == 2, :);
T_Traj3P = T_Conc(ARMTRAJ58 == 3, :);
T_Traj4P = T_Conc(ARMTRAJ58 == 4, :);
T_Traj5P = T_Conc(ARMTRAJ58 == 5, :);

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
    startTime = T_Conc.Start(i)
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
    ACSMChloride(i) = nanmedian(ACSMChlorideLoop)
    ACSMNitrate(i) = nanmedian(ACSMNitrateLoop);
    ACSMAmmonium(i) = nanmedian(ACSMAmmoniumLoop);
    ACSMSulfate(i) = nanmedian(ACSMSulfateLoop);
    intervalIndoorIndices = IndoorTime >= startTime & IndoorTime <= stopTime;
    Indoorloop = IndoorTemp(intervalIndoorIndices);
    IndoorTempValues(i) = nanmedian(Indoorloop);
end

CPCValues = [];
OzoneValues = [];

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

SVOOAValues = NaN(numIntervals, 1);
HOAValues = NaN(numIntervals, 1);
MSAValues = NaN(numIntervals, 1);
LVOOAValues = NaN(numIntervals, 1);

for i = 1:numIntervals
    startTime = T_Conc.Start(i)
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

%% 
% Figure 4 Prototype and Table S9
% === Setup ===
meanVars = {'Alcohol_Sum_', 'Alkane', 'Amine', 'Acid_Sum_', 'Carbonyl'};
customColors = [255/255 0 255/255;      % Alcohol - Magenta
                0 0 255/255;            % Alkane - Blue
                255/255 128/255 0;      % Amine - Orange
                0 1 0;                  % Acid - Green
                0 128/255 128/255];     % Carbonyl - Teal

T_list = {T_Traj1, T_Traj2, T_Traj3, T_Traj4, T_Traj5};

numSpecies = numel(meanVars);
numTraj = numel(T_list);

% === Calculate means, stds, and sample sizes for OFG ===
meanMatrix = zeros(numSpecies, numTraj);
stdMatrix = zeros(numSpecies, numTraj);
sampleSizes = zeros(numTraj,1);




for i = 1:numTraj
    T = T_list{i};
    meanMatrix(:, i) = mean(T{:, meanVars}, 1)';
    stdMatrix(:, i) = std(T{:, meanVars}, 0, 1)'; % std across rows for each species
    sampleSizes(i) = height(T);
end

meanMatrixCP = meanMatrix';
stdMatrixCP = stdMatrix';

% Ensure meanMatrixCP and stdMatrixCP are the same size
if ~isequal(size(meanMatrixCP), size(stdMatrixCP))
    error('meanMatrixCP and stdMatrixCP must have the same dimensions.');
end

% Initialize output cell array
CombinedCell = cell(size(meanMatrixCP));

% Fill each cell with "mean ± std" (2 significant figures)
for i = 1:numel(meanMatrixCP)
    CombinedCell{i} = sprintf('%.2g ± %.2g', meanMatrixCP(i), stdMatrixCP(i));
end

% Display the resulting cell array
disp(CombinedCell);

sumStd = sum(stdMatrix,1); % sum of stds for error bar height (OFG)

% Normalize sample sizes for bar width scaling
minWidth = 0.5;
maxWidth = 5;
sampleSizesNorm = (sampleSizes - min(sampleSizes)) / (max(sampleSizes) - min(sampleSizes));
barWidths = minWidth + sampleSizesNorm * (maxWidth - minWidth);

% Calculate x positions for bars side by side with gaps
gap = 1;
xPositions = zeros(numTraj,1);
for i = 1:numTraj
    if i == 1
        xPositions(i) = barWidths(i)/2;
    else
        xPositions(i) = xPositions(i-1) + barWidths(i-1)/2 + gap + barWidths(i)/2;
    end
end

% === Plot ===
figure('Position', [100 100 900 500])
t = tiledlayout(1,2, 'TileSpacing', 'compact', 'Padding', 'compact');

% --- Plot 1: OFG ---
nexttile(1)
hold on

for trajIdx = 1:numTraj
    xCenter = xPositions(trajIdx);
    bw = barWidths(trajIdx);
    bottom = 0;
    for speciesIdx = 1:numSpecies
        yHeight = meanMatrix(speciesIdx, trajIdx);
        rectangle('Position', [xCenter - bw/2, bottom, bw, yHeight], ...
                  'FaceColor', customColors(speciesIdx,:), 'EdgeColor', 'k');
        bottom = bottom + yHeight;
    end
    errorbar(xCenter, bottom, sumStd(trajIdx), 'k', 'LineWidth', 1.5, 'CapSize', 10)
end

xlim([0, xPositions(end) + barWidths(end)/2])
ylim([0 3.5])
xticks(xPositions)
xticklabels({'CNW','LALB','SOU','EAS','MWE'})
xtickangle(0)
ax = gca;
ax.XAxis.FontSize = 12;
ylabel('Mass Concentration (µg/m^3)', 'FontSize', 16)
%title('<1 µm Mt. Soledad Back-Trajectory Comparison OFG', 'FontSize', 12)
text(0.98, 0.98, sprintf('<1 µm Mt. Soledad\nOFG By Back-Trajectory'), ...
    'Units', 'normalized', 'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'top', 'FontSize', 10);

box on
%grid on
hold off

% Legend
for i = 1:numSpecies
    h(i) = patch(NaN, NaN, customColors(i,:));
end
legend(h, 'Alcohol','Alkane','Amine','Acid','Carbonyl', 'Box', 'off', 'Location', 'northwest', 'FontSize', 14)

% === Setup for G_Factor ===
gFactorVars = {'G_Factor_1', 'G_Factor_2', 'G_Factor_3', 'G_Factor_4'};
customColorsG = [0 0 0.5;    % FF1 - Dark Blue
                 0 0.75 1;   % FF2 - Cyan
                 1 0.08 0.58; % Salt - Pink
                 0.5 0 0.13]; % BB - Dark Red

meanMatrixGF = zeros(numel(gFactorVars), numTraj);
stdMatrixGF = zeros(numel(gFactorVars), numTraj);
sampleSizesGF = zeros(numTraj,1);


for i = 1:numTraj
    T = T_list{i};
    meanMatrixGF(:, i) = mean(T{:, gFactorVars}, 1)';
    stdMatrixGF(:, i) = std(T{:, gFactorVars}, 0, 1)'; % std across rows for each GF species
    sampleSizesGF(i) = height(T);
end

meanMatrixGFCP = meanMatrixGF';
stdMatrixGFCP = stdMatrixGF';

% Ensure meanMatrixCP and stdMatrixCP are the same size
if ~isequal(size(meanMatrixGFCP), size(stdMatrixGFCP))
    error('meanMatrixCP and stdMatrixCP must have the same dimensions.');
end

% Initialize output cell array
CombinedCellGF = cell(size(meanMatrixGFCP));

% Fill each cell with "mean ± std" (2 significant figures)
for i = 1:numel(meanMatrixGFCP)
    CombinedCellGF{i} = sprintf('%.2g ± %.2g', meanMatrixGFCP(i), stdMatrixGFCP(i));
end

% Display the resulting cell array
disp(CombinedCellGF);

sumStdGF = sum(stdMatrixGF,1);

sampleSizesNormGF = (sampleSizesGF - min(sampleSizesGF)) / (max(sampleSizesGF) - min(sampleSizesGF));
barWidthsGF = minWidth + sampleSizesNormGF * (maxWidth - minWidth);

xPositionsGF = zeros(numTraj,1);
for i = 1:numTraj
    if i == 1
        xPositionsGF(i) = barWidthsGF(i)/2;
    else
        xPositionsGF(i) = xPositionsGF(i-1) + barWidthsGF(i-1)/2 + gap + barWidthsGF(i)/2;
    end
end

nexttile(2)
hold on

for trajIdx = 1:numTraj
    xCenter = xPositionsGF(trajIdx);
    bw = barWidthsGF(trajIdx);
    bottom = 0;
    for speciesIdx = 1:numel(gFactorVars)
        yHeight = meanMatrixGF(speciesIdx, trajIdx);
        rectangle('Position', [xCenter - bw/2, bottom, bw, yHeight], ...
                  'FaceColor', customColorsG(speciesIdx,:), 'EdgeColor', 'k');
        bottom = bottom + yHeight;
    end
    errorbar(xCenter, bottom, sumStdGF(trajIdx), 'k', 'LineWidth', 1.5, 'CapSize', 10)
end

xlim([0, xPositionsGF(end) + barWidthsGF(end)/2])
ylim([0 3.5])
xticks(xPositionsGF)
xticklabels({'CNW','LALB','SOU','EAS','MWE'})
xtickangle(0)
ax = gca;
ax.XAxis.FontSize = 12;
ylabel('', 'FontSize', 14)
%title('<1 µm Mt. Soledad Back-Trajectory Comparison OFG', 'FontSize', 12)
text(0.98, 0.98, sprintf('<1 µm Mt. Soledad\nPMF By Back-Trajectory'), ...
    'Units', 'normalized', 'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'top', 'FontSize', 10);
box on
%grid on
yticklabels('')

hold off

% Legend for G_Factor
for i = 1:numel(gFactorVars)
    h(i) = patch(NaN, NaN, customColorsG(i,:));
end
legend(h, {'SC','FF','DC','BB'}, ...
       'Box', 'off', 'Location', 'northwest', 'FontSize', 14)

%
% ---- Normalize CombinedCellGF ----
[numRowsGF,numColsGF] = size(CombinedCellGF);
meansGF = zeros(numRowsGF,numColsGF);
stdsGF  = zeros(numRowsGF,numColsGF);

for i = 1:numRowsGF
    for j = 1:numColsGF
        parts = split(CombinedCellGF{i,j}, '±');
        meansGF(i,j) = str2double(strtrim(parts{1}));
        stdsGF(i,j)  = str2double(strtrim(parts{2}));
    end
    rowSum = sum(meansGF(i,:));
    meansGF(i,:) = meansGF(i,:) / rowSum * 100;
    stdsGF(i,:)  = stdsGF(i,:)  / rowSum * 100;
end

CombinedCellGF_Normalized = cell(numRowsGF,numColsGF);
for i = 1:numRowsGF
    for j = 1:numColsGF
        CombinedCellGF_Normalized{i,j} = sprintf('%.2g ± %.2g', meansGF(i,j), stdsGF(i,j));
    end
end

% ---- Normalize CombinedCell ----
[numRowsC,numColsC] = size(CombinedCell);
meansC = zeros(numRowsC,numColsC);
stdsC  = zeros(numRowsC,numColsC);

for i = 1:numRowsC
    for j = 1:numColsC
        parts = split(CombinedCell{i,j}, '±');
        meansC(i,j) = str2double(strtrim(parts{1}));
        stdsC(i,j)  = str2double(strtrim(parts{2}));
    end
    rowSum = sum(meansC(i,:));
    meansC(i,:) = meansC(i,:) / rowSum * 100;
    stdsC(i,:)  = stdsC(i,:)  / rowSum * 100;
end

CombinedCell_Normalized = cell(numRowsC,numColsC);
for i = 1:numRowsC
    for j = 1:numColsC
        CombinedCell_Normalized{i,j} = sprintf('%.2g ± %.2g', meansC(i,j), stdsC(i,j));
    end
end

% Display results
CombinedCellGF_Normalized
CombinedCell_Normalized


%% Table S9
% Variables to normalize to percent
vars_percent = {'Alcohol_Sum_', 'Alkane', 'Acid_Sum_', 'Carbonyl', 'Amine'};

% Function to process each table
calcStats = @(tbl) ...
    [ table(vars_percent', ...
            nanmean((tbl{:, vars_percent} ./ nansum(tbl{:, vars_percent}, 2)) * 100, 1)', ...
            nanstd((tbl{:, vars_percent} ./ nansum(tbl{:, vars_percent}, 2)) * 100, 0, 1)', ...
            'VariableNames', {'Variable', 'NaN_Mean', 'NaN_StdDev'}); ...
      table({'OMsum'}', ...
            nanmean(nansum(tbl{:, vars_percent}, 2)), ...
            nanstd(nansum(tbl{:, vars_percent}, 2)), ...
            'VariableNames', {'Variable', 'NaN_Mean', 'NaN_StdDev'}) ];

% Calculate for each table
stats_Traj1 = calcStats(T_Traj1);
stats_Traj2 = calcStats(T_Traj2);
stats_Traj3 = calcStats(T_Traj3);

% Display results
disp('Stats for T_Traj1:')
disp(stats_Traj1)
disp('Stats for T_Traj2:')
disp(stats_Traj2)
disp('Stats for T_Traj3:')
disp(stats_Traj3)

%%
% Variables to process
vars = {'Alcohol_Sum_', 'Alkane', 'Acid_Sum_', 'Carbonyl', 'Amine'};

% Function to process each table
calcStats = @(tbl) struct( ...
    'Normalized', [ table(vars', ...
                  nanmean((tbl{:, vars} ./ nansum(tbl{:, vars}, 2)) * 100, 1)', ...
                  nanstd((tbl{:, vars} ./ nansum(tbl{:, vars}, 2)) * 100, 0, 1)', ...
                  'VariableNames', {'Variable', 'NaN_Mean_Percent', 'NaN_StdDev_Percent'}); ...
                  table({'OMsum'}', ...
                  nanmean(nansum(tbl{:, vars}, 2)), ...
                  nanstd(nansum(tbl{:, vars}, 2)), ...
                  'VariableNames', {'Variable', 'NaN_Mean_Percent', 'NaN_StdDev_Percent'}) ], ...
    'Raw',        [ table(vars', ...
                  nanmean(tbl{:, vars}, 1)', ...
                  nanstd(tbl{:, vars}, 0, 1)', ...
                  'VariableNames', {'Variable', 'NaN_Mean_Raw', 'NaN_StdDev_Raw'}); ...
                  table({'OMsum'}', ...
                  nanmean(nansum(tbl{:, vars}, 2)), ...
                  nanstd(nansum(tbl{:, vars}, 2)), ...
                  'VariableNames', {'Variable', 'NaN_Mean_Raw', 'NaN_StdDev_Raw'}) ] ...
);

% Calculate for each table
stats_Traj1 = calcStats(T_Traj1);
stats_Traj2 = calcStats(T_Traj2);
stats_Traj3 = calcStats(T_Traj3);

% Display results
disp('--- T_Traj1 Normalized to Percent ---')
disp(stats_Traj1.Normalized)
disp('--- T_Traj1 Raw ---')
disp(stats_Traj1.Raw)

disp('--- T_Traj2 Normalized to Percent ---')
disp(stats_Traj2.Normalized)
disp('--- T_Traj2 Raw ---')
disp(stats_Traj2.Raw)

disp('--- T_Traj3 Normalized to Percent ---')
disp(stats_Traj3.Normalized)
disp('--- T_Traj3 Raw ---')
disp(stats_Traj3.Raw)

%%
% Chemical vars and G_Factor vars
chem_vars = {'Alcohol_Sum_', 'Alkane', 'Acid_Sum_', 'Carbonyl', 'Amine'};
gfactor_vars = {'G_Factor_1', 'G_Factor_2', 'G_Factor_3', 'G_Factor_4'};

% Function to calculate stats for one table
calcStats = @(tbl) struct( ...
    'Normalized_Chem', ...
        table(chem_vars', ...
              nanmean((tbl{:, chem_vars} ./ nansum(tbl{:, chem_vars}, 2)) * 100, 1)', ...
              nanstd((tbl{:, chem_vars} ./ nansum(tbl{:, chem_vars}, 2)) * 100, 0, 1)', ...
              'VariableNames', {'Variable', 'NaN_Mean_Percent', 'NaN_StdDev_Percent'}), ...
    'Normalized_GFactor', ...
        table(gfactor_vars', ...
              nanmean((tbl{:, gfactor_vars} ./ nansum(tbl{:, gfactor_vars}, 2)) * 100, 1)', ...
              nanstd((tbl{:, gfactor_vars} ./ nansum(tbl{:, gfactor_vars}, 2)) * 100, 0, 1)', ...
              'VariableNames', {'Variable', 'NaN_Mean_Percent', 'NaN_StdDev_Percent'}), ...
    'Raw_Chem', ...
        table(chem_vars', ...
              nanmean(tbl{:, chem_vars}, 1)', ...
              nanstd(tbl{:, chem_vars}, 0, 1)', ...
              'VariableNames', {'Variable', 'NaN_Mean_Raw', 'NaN_StdDev_Raw'}), ...
    'Raw_GFactor', ...
        table(gfactor_vars', ...
              nanmean(tbl{:, gfactor_vars}, 1)', ...
              nanstd(tbl{:, gfactor_vars}, 0, 1)', ...
              'VariableNames', {'Variable', 'NaN_Mean_Raw', 'NaN_StdDev_Raw'}), ...
    'OMsum', ...
        table({'OMsum'}', ...
              nanmean(nansum(tbl{:, chem_vars}, 2)), ...
              nanstd(nansum(tbl{:, chem_vars}, 2)), ...
              'VariableNames', {'Variable', 'NaN_Mean_Raw', 'NaN_StdDev_Raw'}) ...
);

% Calculate for each table
stats_Traj1 = calcStats(T_Traj1);
stats_Traj2 = calcStats(T_Traj2);
stats_Traj3 = calcStats(T_Traj3);

% Display results
disp('--- T_Traj1 Normalized Chemical Vars ---')
disp(stats_Traj1.Normalized_Chem)
disp('--- T_Traj1 Normalized G_Factor Vars ---')
disp(stats_Traj1.Normalized_GFactor)
disp('--- T_Traj1 Raw Chemical Vars ---')
disp(stats_Traj1.Raw_Chem)
disp('--- T_Traj1 Raw G_Factor Vars ---')
disp(stats_Traj1.Raw_GFactor)
disp('--- T_Traj1 OMsum ---')
disp(stats_Traj1.OMsum)

disp('--- T_Traj2 Normalized Chemical Vars ---')
disp(stats_Traj2.Normalized_Chem)
disp('--- T_Traj2 Normalized G_Factor Vars ---')
disp(stats_Traj2.Normalized_GFactor)
disp('--- T_Traj2 Raw Chemical Vars ---')
disp(stats_Traj2.Raw_Chem)
disp('--- T_Traj2 Raw G_Factor Vars ---')
disp(stats_Traj2.Raw_GFactor)
disp('--- T_Traj2 OMsum ---')
disp(stats_Traj2.OMsum)

disp('--- T_Traj3 Normalized Chemical Vars ---')
disp(stats_Traj3.Normalized_Chem)
disp('--- T_Traj3 Normalized G_Factor Vars ---')
disp(stats_Traj3.Normalized_GFactor)
disp('--- T_Traj3 Raw Chemical Vars ---')
disp(stats_Traj3.Raw_Chem)
disp('--- T_Traj3 Raw G_Factor Vars ---')
disp(stats_Traj3.Raw_GFactor)
disp('--- T_Traj3 OMsum ---')
disp(stats_Traj3.OMsum)


%%
% Chemical vars and G_Factor vars
chem_vars = {'Alcohol_Sum_', 'Alkane', 'Acid_Sum_', 'Carbonyl', 'Amine'};
gfactor_vars = {'G_Factor_1', 'G_Factor_2', 'G_Factor_3', 'G_Factor_4'};

% Function to calculate stats for one table
calcStats = @(tbl) struct( ...
    'Normalized_Chem', ...
        table(chem_vars', ...
              nanmean((tbl{:, chem_vars} ./ nansum(tbl{:, chem_vars}, 2)) * 100, 1)', ...
              nanstd((tbl{:, chem_vars} ./ nansum(tbl{:, chem_vars}, 2)) * 100, 0, 1)', ...
              'VariableNames', {'Variable', 'NaN_Mean_Percent', 'NaN_StdDev_Percent'}), ...
    'Normalized_GFactor', ...
        table(gfactor_vars', ...
              nanmean((tbl{:, gfactor_vars} ./ nansum(tbl{:, gfactor_vars}, 2)) * 100, 1)', ...
              nanstd((tbl{:, gfactor_vars} ./ nansum(tbl{:, gfactor_vars}, 2)) * 100, 0, 1)', ...
              'VariableNames', {'Variable', 'NaN_Mean_Percent', 'NaN_StdDev_Percent'}), ...
    'Raw_Chem', ...
        table(chem_vars', ...
              nanmean(tbl{:, chem_vars}, 1)', ...
              nanstd(tbl{:, chem_vars}, 0, 1)', ...
              'VariableNames', {'Variable', 'NaN_Mean_Raw', 'NaN_StdDev_Raw'}), ...
    'Raw_GFactor', ...
        table(gfactor_vars', ...
              nanmean(tbl{:, gfactor_vars}, 1)', ...
              nanstd(tbl{:, gfactor_vars}, 0, 1)', ...
              'VariableNames', {'Variable', 'NaN_Mean_Raw', 'NaN_StdDev_Raw'}), ...
    'OMsum', ...
        table({'OMsum'}', ...
              nanmean(nansum(tbl{:, chem_vars}, 2)), ...
              nanstd(nansum(tbl{:, chem_vars}, 2)), ...
              'VariableNames', {'Variable', 'NaN_Mean_Raw', 'NaN_StdDev_Raw'}) ...
);

% Calculate for each table
stats_Traj1 = calcStats(T_Traj1);
stats_Traj2 = calcStats(T_Traj2);
stats_Traj3 = calcStats(T_Traj3);
stats_Traj4 = calcStats(T_Traj4);
stats_Traj5 = calcStats(T_Traj5);

% Display results for all
tables = {'T_Traj1', 'T_Traj2', 'T_Traj3', 'T_Traj4', 'T_Traj5'};
stats = {stats_Traj1, stats_Traj2, stats_Traj3, stats_Traj4, stats_Traj5};

for i = 1:numel(tables)
    fprintf('--- %s Normalized Chemical Vars ---\n', tables{i})
    disp(stats{i}.Normalized_Chem)
    fprintf('--- %s Normalized G_Factor Vars ---\n', tables{i})
    disp(stats{i}.Normalized_GFactor)
    fprintf('--- %s Raw Chemical Vars ---\n', tables{i})
    disp(stats{i}.Raw_Chem)
    fprintf('--- %s Raw G_Factor Vars ---\n', tables{i})
    disp(stats{i}.Raw_GFactor)
    fprintf('--- %s OMsum ---\n', tables{i})
    disp(stats{i}.OMsum)
end



%% Figure 4
rawData = {
176,'0.14+0.17',  '0.41+0.33',  '0.061+0.086', '0.1+0.21',   '0.065+0.19';
176,'0.13+0.12',  '0.4+0.36',   '0.037+0.055', '0.14+0.27',  '0.046+0.13';
34,'0.24+0.24',  '0.53+0.36',  '0.17+0.16',   '0.11+0.31',  '0.12+0.17';
41,'0.21+0.18',  '0.45+0.37',  '0.099+0.11',  '0.083+0.13', '0.14+0.23';
17,'0.1+0.082',  '0.31+0.3',   '0.04+0.045',  '0.13+0.29',  '0.022+0.092';
14,'0.14+0.092', '0.48+0.39',  '0.055+0.064', '0.15+0.25',  '0.037+0.093';
17,'0.42+0.5',   '0.26+0.24',  '0.16+0.19',   '0.026+0.032','0.023+0.069';
24,'0.57+0.51',  '0.24+0.25',  '0.14+0.12',   '0.1+0.11',   '0.041+0.16';
6,'0.12+0.11',  '0.094+0.13', '0.032+0.039', '0.0093+0.01','0+0';
2,'0.083+0.12', '0.046+0.023','0.018+0.0039','0+0',        '0+0'
};

[numSamples, ~] = size(rawData);

means = zeros(numSamples,5);
stds  = zeros(numSamples,5);
sampleSizes = zeros(numSamples,1);

for i = 1:numSamples
    sampleSizes(i) = rawData{i,1};
    for j = 1:5
        parts = split(rawData{i,j+1}, '+');
        means(i,j) = str2double(parts{1});
        stds(i,j)  = str2double(parts{2});
    end
end

sumStd = sum(stds,2);

minWidth = 0.5;
maxWidth = 3;
sampleSizesNorm = (sampleSizes - min(sampleSizes)) / (max(sampleSizes) - min(sampleSizes));
barWidths = minWidth + sampleSizesNorm * (maxWidth - minWidth);

extraGap = 1.5;
xPos = zeros(numSamples,1);
for i = 1:numSamples
    if i == 1
        xPos(i) = barWidths(i)/2;
    else
        xPos(i) = xPos(i-1) + barWidths(i-1)/2 + barWidths(i)/2;
        if mod(i-1,2) == 0
            xPos(i) = xPos(i) + extraGap;
        end
    end
end

pairLabels = {'CNW', 'LALB', 'SOU', 'EAS', 'MWE'};
numPairs = numSamples / 2;
xtickPos = zeros(1,numPairs);
for k = 1:numPairs
    idx1 = 2*k-1;
    idx2 = 2*k;
    xtickPos(k) = (xPos(idx1) + xPos(idx2)) / 2;
end

figure('Position',[100 100 1400 500])
tiledlayout(1,2,'TileSpacing','compact','Padding','compact')
nexttile(1)
hold on

customColors = [255/255 0 255/255; 0 0 255/255; 255/255 128/255 0; 0 1 0; 0 128/255 128/255];

for i = 1:numSamples
    bottom = 0;
    bw = barWidths(i);
    xCenter = xPos(i);
    for j = 1:5
        rectangle('Position',[xCenter-bw/2, bottom, bw, means(i,j)], ...
                  'FaceColor', customColors(j,:), 'EdgeColor','k');
        bottom = bottom + means(i,j);
    end
    errorbar(xCenter, bottom, sumStd(i), 'k', 'LineWidth',1.5,'CapSize',8)
    
    % Add horizontal stripes to every 2nd bar
    if mod(i,2) == 0
        yStripe = 0:0.2:bottom;
        for y = yStripe
            plot([xCenter-bw/2, xCenter+bw/2], [y y], 'w', 'LineWidth', 1.5);
        end
    end
end

xlim([0 xPos(end)+barWidths(end)/2])
ylabel('Mass Concentration (µg/m^3)','fontsize',16)
xticks(xtickPos)
xticklabels(pairLabels)
xtickangle(45)
ax = gca;
ax.XAxis.FontSize = 16;
box on
hold off

for j = 1:5
    h(j) = patch(NaN,NaN,customColors(j,:));
end
legend(h, {'Alcohol','Alkane','Amine','Acid','Carbonyl'}, 'Location','northwest','Box','off','fontsize',16)
ylim([0 3.5])

rawData2 = {
176,'0.47+0.45', '0.28+0.39', '0.14+0.24', '0.14+0.25';
176,'0.41+0.5',  '0.23+0.29', '0.1+0.15',  '0.23+0.23';
34,'0.51+0.49', '0.41+0.5',  '0.28+0.4',  '0.36+0.32';
41,'0.33+0.48', '0.19+0.26','0.15+0.14','0.31+0.24';
17,'0.37+0.51', '0.21+0.24','0.12+0.13','0.11+0.13';
14,'0.35+0.41', '0.19+0.22','0.084+0.061','0.24+0.18';
17,'0.071+0.078','0.11+0.15','0.6+0.7',  '0.17+0.16';
24,'0.033+0.087','0.04+0.084','0.49+0.48','0.14+0.17';
6,'0.056+0.11','0.069+0.15','0.21+0.22','0.028+0.027';
2,'0.0037+0.0052','0.056+0.023','0.13+0.13','0.012+0.017';
};

[numSamples2, ~] = size(rawData2);
means2 = zeros(numSamples2,4);
stds2  = zeros(numSamples2,4);
sampleSizes2 = zeros(numSamples2,1);

for i = 1:numSamples2
    sampleSizes2(i) = rawData2{i,1};
    for j = 1:4
        parts = split(rawData2{i,j+1}, '+');
        means2(i,j) = str2double(parts{1});
        stds2(i,j)  = str2double(parts{2});
    end
end
sumStd2 = sum(stds2,2);

sampleSizesNorm2 = (sampleSizes2 - min(sampleSizes2)) / (max(sampleSizes2) - min(sampleSizes2));
barWidths2 = minWidth + sampleSizesNorm2 * (maxWidth - minWidth);

xPos2 = zeros(numSamples2,1);
for i = 1:numSamples2
    if i == 1
        xPos2(i) = barWidths2(i)/2;
    else
        xPos2(i) = xPos2(i-1) + barWidths2(i-1)/2 + barWidths2(i)/2;
        if mod(i-1,2) == 0
            xPos2(i) = xPos2(i) + extraGap;
        end
    end
end

nexttile(2)
hold on
customColors2 = [0 0 0.5; 0 0.75 1; 1 0.08 0.58; 0.5 0 0.13];

for i = 1:numSamples2
    bottom = 0;
    bw = barWidths2(i);
    xCenter = xPos2(i);
    for j = 1:4
        rectangle('Position',[xCenter-bw/2, bottom, bw, means2(i,j)], ...
                  'FaceColor', customColors2(j,:), 'EdgeColor','k');
        bottom = bottom + means2(i,j);
    end
    errorbar(xCenter, bottom, sumStd2(i), 'k', 'LineWidth',1.5,'CapSize',8)
    
    if mod(i,2) == 0
        yStripe = 0:0.2:bottom;
        for y = yStripe
            plot([xCenter-bw/2, xCenter+bw/2], [y y], 'w', 'LineWidth', 1.5);
        end
    end
end

xlim([0 xPos2(end)+barWidths2(end)/2])
xticks(xtickPos)
xticklabels(pairLabels)
xtickangle(45)
ax = gca;
ax.XAxis.FontSize = 16;
box on
hold off
yticklabels('')

for j = 1:4
    h(j) = patch(NaN,NaN,customColors2(j,:));
end
legend(h, {'SC','FF','DC','BB'}, 'Location','northwest','Box','off','fontsize',16)
ylim([0 3.5])



%% Table S8
% Variable names
varNames = {'Alcohol_Sum_', 'Alkane', 'Amine', 'Acid_Sum_', 'Carbonyl'};

% Initialize arrays
Sol_Mean = zeros(1, numel(varNames));
Sol_STD  = zeros(1, numel(varNames));
Pier_Mean = zeros(1, numel(varNames));
Pier_STD  = zeros(1, numel(varNames));

% Loop through variables and calculate
for i = 1:numel(varNames)
    Sol_Mean(i) = nanmean(T_Sol.(varNames{i}));
    Sol_STD(i)  = nanstd(T_Sol.(varNames{i}));
    Pier_Mean(i) = nanmean(T_Pier.(varNames{i}));
    Pier_STD(i)  = nanstd(T_Pier.(varNames{i}));
end

% Display results neatly
fprintf('\n%-12s | %-20s | %-20s\n', 'Variable', 'T_Sol (mean ± std)', 'T_Pier (mean ± std)');
fprintf('---------------------------------------------------------------\n');
for i = 1:numel(varNames)
    fprintf('%-12s | %7.3f ± %-7.3f | %7.3f ± %-7.3f\n', ...
        varNames{i}, Sol_Mean(i), Sol_STD(i), Pier_Mean(i), Pier_STD(i));
end

%% Table S7
meanVars = {'Alcohol_Sum_', 'Alkane', 'Amine', 'Acid_Sum_', 'Carbonyl'};
customColors = [255/255 0 255/255;      % Alcohol - Magenta
                0 0 255/255;            % Alkane - Blue
                255/255 128/255 0;      % Amine - Orange
                0 1 0;                  % Acid - Green
                0 128/255 128/255];     % Carbonyl - Teal

T_list = {T_Traj1, T_Traj2, T_Traj3, T_Traj4, T_Traj5};

meanVars = {'Alcohol_Sum_', 'Alkane', 'Amine', 'Acid_Sum_', 'Carbonyl'};
T_list = {T_Traj1, T_Traj2, T_Traj3, T_Traj4, T_Traj5};
trajNames = {'Traj1', 'Traj2', 'Traj3', 'Traj4', 'Traj5'};

% Get all unique pairs
pairs = nchoosek(1:numel(T_list), 2);

% Initialize results cell
results = cell(numel(meanVars), size(pairs,1)+1);
results(:,1) = meanVars; % first column = variable names

% Loop over each variable
for v = 1:numel(meanVars)
    varName = meanVars{v};
    for p = 1:size(pairs,1)
        i = pairs(p,1);
        j = pairs(p,2);
        % Get non-NaN data
        x = T_list{i}.(varName);
        y = T_list{j}.(varName);
        % Unpaired two-sample t-test (unequal variances)
        [~, pval] = ttest2(x, y, 'Vartype', 'unequal');
        
        % Round to 2 significant figures
        if pval == 0
            pval_round = 0;
        else
            pval_round = round(pval, 1 - floor(log10(abs(pval))));
        end
        
        results{v, p+1} = pval_round;
    end
end

% Create variable names for columns
pairLabels = arrayfun(@(r) sprintf('%s_vs_%s', trajNames{pairs(r,1)}, trajNames{pairs(r,2)}), ...
                      1:size(pairs,1), 'UniformOutput', false);
colNames = [{'Species'}, pairLabels];

% Convert to table
pvalTable = cell2table(results, 'VariableNames', colNames);

% Display
disp(pvalTable);

%% Table S7
% Define variables
meanVars = {'Alcohol_Sum_', 'Alkane', 'Amine', 'Acid_Sum_', 'Carbonyl'};
T_list = {T_Traj1, T_Traj2, T_Traj3, T_Traj4, T_Traj5};
trajNames = {'Traj1', 'Traj2', 'Traj3', 'Traj4', 'Traj5'};

% Get all unique pairs
pairs = nchoosek(1:numel(T_list), 2);

% Create header row
header = ['Species', arrayfun(@(r) sprintf('%s_vs_%s', trajNames{pairs(r,1)}, trajNames{pairs(r,2)}), 1:size(pairs,1), 'UniformOutput', false)];
fprintf('%s\t', header{:});
fprintf('\n');

% Loop over each variable
for v = 1:numel(meanVars)
    varName = meanVars{v};
    fprintf('%s\t', varName);  % Species name
    
    for p = 1:size(pairs,1)
        i = pairs(p,1);
        j = pairs(p,2);
        
        x = T_list{i}.(varName);
        y = T_list{j}.(varName);
        
        % Unpaired t-test (unequal variances)
        [~, pval] = ttest2(x, y, 'Vartype', 'unequal');
        
        % Round to 2 significant figures
        if pval == 0
            pval_round = 0;
        else
            pval_round = round(pval, 1 - floor(log10(abs(pval))));
        end
        
        % Print with tab
        fprintf('%g\t', pval_round);
    end
    fprintf('\n');  % New row
end

%% Table S8
% Define variables
meanVars = {'Alcohol_Sum_', 'Alkane', 'Amine', 'Acid_Sum_', 'Carbonyl'};
T_list = {T_Traj1, T_Traj2, T_Traj3, T_Traj4, T_Traj5};
trajNames = {'Traj1', 'Traj2', 'Traj3', 'Traj4', 'Traj5'};

% Normalize each trajectory table by percent across the species
for t = 1:numel(T_list)
    T = T_list{t};
    % Sum across the 5 species for each row
    rowSum = sum(table2array(T(:, meanVars)), 2, 'omitnan'); % sum ignoring NaNs
    
    % Normalize each species by the row sum
    for v = 1:numel(meanVars)
        T.(meanVars{v}) = T.(meanVars{v}) ./ rowSum * 100;  % percent
    end
    T_list{t} = T; % update the table
end

% Now do the pairwise t-tests as before
pairs = nchoosek(1:numel(T_list), 2);

% Create header row
header = ['Species', arrayfun(@(r) sprintf('%s_vs_%s', trajNames{pairs(r,1)}, trajNames{pairs(r,2)}), 1:size(pairs,1), 'UniformOutput', false)];
fprintf('%s\t', header{:});
fprintf('\n');

for v = 1:numel(meanVars)
    varName = meanVars{v};
    fprintf('%s\t', varName);
    
    for p = 1:size(pairs,1)
        i = pairs(p,1);
        j = pairs(p,2);
        
        x = T_list{i}.(varName);
        y = T_list{j}.(varName);
        
        % Unpaired t-test (unequal variances)
        [~, pval] = ttest2(x, y, 'Vartype', 'unequal');
        
        % Round to 2 significant figures
        if pval == 0
            pval_round = 0;
        else
            pval_round = round(pval, 1 - floor(log10(abs(pval))));
        end
        
        fprintf('%g\t', pval_round);
    end
    fprintf('\n');
end
