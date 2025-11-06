%Author: Christian Pelayo
%Affiliation: Scripps Institution of Oceanography
%Purpose: Creates size distribution plot at Soledad
%Makes Figure 5a
%Date Last Edited: 11/05/25
 
clear
clc
close all

cd 'D:\EPCAPE Correlations'

T_Conc = readtable('FTIRLibraryReuploadConc072924 - UCSDLibraryUploadBDL=0KeepUnidAlc1AcidSTDRep073024.csv');
TTraj = readtable('EPCAPE_trajectory_cluster_UTC_updated.csv');
T_Conc = readtable('UCSDLibraryFTIRv102125 - -30highlow.csv');
T_APS = readtable('CombinedAPSData.csv');

condition1 = T_Conc.x3OFG == 1;          % x3OFG is 1
condition2 = T_Conc.Alkane > 0;          % Alkane is positive
condition3 = T_Conc.MaintenanceFlag == 0; % MaintenanceFlag is 0
condition4 = T_Conc.FilterMask == 1;         % FilterMask is 1
condition5 = T_Conc.volume > 3;
condition6 = T_Conc.HydrateMask041924 == 0;

combinedCondition = condition1  & condition3 & condition4 & condition5;
T_Conc = T_Conc(combinedCondition, :);


meanOM = nanmean(T_Conc.OMsum);
subsetTable = T_Conc(:, 5:9);
concarray = table2array(subsetTable);

concarray = nanmean(concarray,1);
rowSums = nansum(concarray, 2); % Calculate the sum of each row
normalizedArray = (concarray ./ rowSums) * 100; % Normalize each row and convert to percentage


MetT = readtable('EPCAPEAppendedMeteorology072324.csv');
MetTime = MetT.Time;
MetRH = MetT.Relative_Humidity;
MetTemp = MetT.Air_Temperature;
MetWS = MetT.Wind_Speed_Average;

Traj_Time = TTraj.DatetimeUTC;
Traj = TTraj.ARMTRAJSFC_FT;

APS_Time = T_APS.Datetime;
APS_Temp = T_APS.Temperature;
% Initialize the cell array to store results
TrajSegments = cell(length(T_Conc.Start), 1);

% Loop through each Start and Stop interval
for i = 1:length(T_Conc.Start)
    % Find the indices where Traj_Time is between Start(i) and Stop(i)
    idx = Traj_Time >= T_Conc.Start(i) & Traj_Time <= T_Conc.Stop(i);
    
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

%Get wavenumber
cd 'C:\PMF\090825PM1Sol'
wavenumber = table2array(readtable('variables.TXT'));

%cd 'C:\PMF\100924UpdatedARMTRAJ15PM1SolMajority58\soln_121'
cd 'C:\PMF\100625SolAmmSub30\soln_094'
G_Table = readtable('G_FACTOR.TXT');
F_Table = readtable('F_FACTOR.TXT');
G_Array = table2array(G_Table);
F_Array = table2array(F_Table);

%Plot factor spectra
figure('Position', [25, 25, 650, 800]);
numRows = size(F_Array, 1); % Number of rows in F_Array

for i = 1:numRows
    subplot(numRows, 1, i); % Create a subplot for each row
    plot(wavenumber, F_Array(i, :),'linewidth',2); % Plot the wavenumber against the current row of F_Array
    xlabel('Wavenumber');
    ylabel('Absorbance');
    title(['Factor ', num2str(i)]); % Title of each plot with row number
    set(gca, 'XDir', 'reverse'); % Reverse the direction of the x-axis
    grid on
    box on
end

sgtitle('Soledad <1 µm 5 Factor Solution, n = 295'); % Set a global title for all subplots

cd 'C:\PMF\090825PM1Sol'
fid = fopen('samples.txt', 'r');
samplenames = textscan(fid, '%s', 'Delimiter', '\n');
samplenames = samplenames{1};

% Find the matching rows based on FilterName in samplenames
[isMatch, idx] = ismember(samplenames, T_Conc.FilterID);

% Keep only rows that have a match, and rearrange them according to samplenames
T_Conc =T_Conc(idx(isMatch), :);
% T_Conc.G_Factor_1 = G_Array(:,1).*4.66;
% T_Conc.G_Factor_2 = G_Array(:,2).*5.32;
% T_Conc.G_Factor_3 = G_Array(:,3).*5.56;
% T_Conc.G_Factor_4 = G_Array(:,4).*10.41;
% T_Conc.G_Factor_5 = G_Array(:,5).*4.51;

% Keep only rows that have a match, and rearrange them according to samplenames
T_Conc =T_Conc(idx(isMatch), :);
% T_Conc.G_Factor_1 = G_Array(:,1).*9.92;%4.66;
% T_Conc.G_Factor_3 = G_Array(:,2).*5.25;%5.32;
% T_Conc.G_Factor_2 = G_Array(:,3).*6.33;%5.56;
% T_Conc.G_Factor_4 = G_Array(:,4).*6.31;%10.41;

T_Conc.G_Factor_1 = G_Array(:,1).*11.5;
T_Conc.G_Factor_2 = G_Array(:,2).*5.43;
T_Conc.G_Factor_3 = G_Array(:,3).*6.36;
T_Conc.G_Factor_4 = G_Array(:,4).*7.1;

%T_Conc.G_Factor_5 = G_Array(:,5).*5;%4.51;
cd 'D:\EPCAPE Correlations'
load('AMSJunkedRemoved091724.mat')

AMSPMF = readtable('_bboa_ - Sheet1.csv');
AMS_PMF_Time = AMSPMF.Time_UTC_;
AMS_PMF_BBOA = AMSPMF.x_bboa_;

% Initialize arrays for storing results
numIntervals = height(T_Conc);
nanmedianValues = NaN(numIntervals, 1);
nanmeanValues = NaN(numIntervals, 1);
RHValues = NaN(numIntervals, 1);
TempValues = NaN(numIntervals, 1);
APSTempValues = NaN(numIntervals, 1);
WSValues = NaN(numIntervals, 1);
% Loop through each interval in T_Conc
for i = 1:numIntervals
    % Get the Start and Stop times
    startTime = T_Conc.Start(i);
    stopTime = T_Conc.Stop(i);
    
    % Find indices of ACSMTime within the interval
    intervalIndices = AMSTime >= startTime & AMSTime <= stopTime;
    
    % Extract relevant values from ACSMOrganicsJunkRemoved
    relevantValues = AMSOrganicsMeanCVI(intervalIndices);

    intervalMetIndices = MetTime >= startTime & MetTime <= stopTime;
    
    % Extract relevant values from ACSMOrganicsJunkRemoved
    RHloop = MetRH(intervalMetIndices);
    Temploop = MetTemp(intervalMetIndices);
    WSloop = MetWS(intervalMetIndices);
    
    % Compute nanmedian and nanmean
    nanmedianValues(i) = nanmedian(relevantValues);
    nanmeanValues(i) = nanmean(relevantValues);
    RHValues(i) = nanmedian(RHloop);
    TempValues(i) = nanmedian(Temploop);
    WSValues(i) = nanmedian(WSloop);

    intervalAPSIndices = APS_Time >= startTime & APS_Time <= stopTime;

    APSTempValues(i) = nanmedian(APS_Temp(intervalAPSIndices));

end

% Loop through each interval in T_Conc
for i = 1:numIntervals
    % Get the Start and Stop times
    startTime = T_Conc.Start(i);
    stopTime = T_Conc.Stop(i);
    
    % Find indices of ACSMTime within the interval
    intervalIndices = AMS_PMF_Time >= startTime & AMS_PMF_Time <= stopTime;
    
    % Extract relevant values from ACSMOrganicsJunkRemoved
    relevantValues = AMS_PMF_BBOA(intervalIndices);

    
    % Compute nanmedian and nanmean
    nanmedianAMSBBOA(i) = nanmedian(relevantValues);

end


% OzoneValues = NaN(numIntervals, 1);
% OzoneTime = T_Ozone.Time;
% Ozone = T_Ozone.Ozone_Concentration;
% 
% % Loop through each interval in T_Conc
% for i = 1:numIntervals
%     % Get the Start and Stop times
%     startTime = T_Conc.Start(i)
%     stopTime = T_Conc.Stop(i);
%     
%     % Find indices of ACSMTime within the interval
%     intervalOzoneIndices = OzoneTime >= startTime & OzoneTime <= stopTime;
%     
%     % Extract relevant values from ACSMOrganicsJunkRemoved
%     relevantValues = Ozone(intervalOzoneIndices);
%     
%     % Compute nanmedian and nanmean
%     OzoneValues(i) = nanmedian(relevantValues);
% 
% end


% Add the results to T_Conc
T_Conc.nanmedianOrganics = nanmedianValues;
T_Conc.nanmeanOrganics = nanmeanValues;
T_Conc.RHValues = RHValues;
T_Conc.TempValues = TempValues;
%T_Conc.OzoneValues = OzoneValues;
T_Conc.APSTempValues = APSTempValues;
T_Conc.WSValues = WSValues;
T_Conc.BBOA = nanmedianAMSBBOA';

% Calculate the lower and upper quartiles (Q1 and Q3)
Q1 = prctile(TempValues, 25);  % 25th percentile (lower quartile)
Q3 = prctile(TempValues, 75);  % 75th percentile (upper quartile)

% Filter rows based on quartiles
lower_quartile_idx = TempValues <= Q1;   % Rows in lower quartile
upper_quartile_idx = TempValues >= Q3;   % Rows in upper quartile

% Create two separate tables
%T_Conc_lower = T_Conc(lower_quartile_idx, :); % Rows in lower quartile
%T_Conc = T_Conc(upper_quartile_idx, :); % Rows in upper quartile


% ARMTRAJ extra code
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

Conc_PM1 = T_Conc;
Conc_PM1 = sortrows(Conc_PM1, 'Start');
%%
cd 'D:\EPCAPE Correlations'

T_Conc = readtable('FTIRLibraryReuploadConc072924 - UCSDLibraryUploadBDL=0KeepUnidAlc1AcidSTDRep073024.csv');

%Get wavenumber
cd 'C:\PMF\090825B05Sol'
wavenumber = table2array(readtable('variables.TXT'));


%Getting factors
cd 'C:\PMF\090825B05Sol\soln_040'
G_Table = readtable('G_FACTOR.TXT');
F_Table = readtable('F_FACTOR.TXT');
G_Array = table2array(G_Table);
F_Array = table2array(F_Table);

%Plot factor spectra
figure('Position', [25, 25, 650, 800]);
numRows = size(F_Array, 1); % Number of rows in F_Array

for i = 1:numRows
    subplot(numRows, 1, i); % Create a subplot for each row
    plot(wavenumber, F_Array(i, :),'linewidth',2); % Plot the wavenumber against the current row of F_Array
    xlabel('Wavenumber');
    ylabel('Absorbance');
    title(['Factor ', num2str(i)]); % Title of each plot with row number
    set(gca, 'XDir', 'reverse'); % Reverse the direction of the x-axis
    grid on
    box on
end

sgtitle('Soledad <0.5 µm 5 Factor Solution, n = 208'); % Set a global title for all subplots

%Join FTIR and PMF
%cd 'D:\EPCAPE Week 100724\100924'
cd 'D:\EPCAPE Correlations'
%ConcT = readtable('EPCAPE_FTIR_Actual_Times_100824.csv');
%Conc_T = readtable('Conc_T_NoHydrates_100924.csv');
Conc_T = readtable('FTIRLibraryReuploadConc072924 - UCSDLibraryUploadBDL=0KeepUnidAlc1AcidSTDRep073024.csv');

cd 'C:\PMF\090825B05Sol'
fid = fopen('samples.txt', 'r');
samplenames = textscan(fid, '%s', 'Delimiter', '\n');
samplenames = samplenames{1};

% Find the matching rows based on FilterName in samplenames
[isMatch, idx] = ismember(samplenames, Conc_T.FilterID);

Conc_T_Rearrange = Conc_T(idx(isMatch), :);
Conc_T_Rearrange.G_Factor_2 = G_Array(:,2).*4.62;
Conc_T_Rearrange.G_Factor_4 = G_Array(:,1).*7.27;
Conc_T_Rearrange.G_Factor_3 = G_Array(:,1).*0;
Conc_T_Rearrange.G_Factor_1 = G_Array(:,2).*4.62.*0; %STD ON

Conc_05 = Conc_T_Rearrange;
Conc_05 = sortrows(Conc_05, 'Start');
%%
%Get wavenumber
cd 'C:\PMF\090825B18Sol'
wavenumber = table2array(readtable('variables.TXT'));


%Getting factors
cd 'C:\PMF\090825B18Sol\soln_040'
G_Table = readtable('G_FACTOR.TXT');
F_Table = readtable('F_FACTOR.TXT');
G_Array = table2array(G_Table);
F_Array = table2array(F_Table);

%Plot factor spectra
figure('Position', [25, 25, 650, 800]);
numRows = size(F_Array, 1); % Number of rows in F_Array

for i = 1:numRows
    subplot(numRows, 1, i); % Create a subplot for each row
    plot(wavenumber, F_Array(i, :),'linewidth',2); % Plot the wavenumber against the current row of F_Array
    xlabel('Wavenumber');
    ylabel('Absorbance');
    title(['Factor ', num2str(i)]); % Title of each plot with row number
    set(gca, 'XDir', 'reverse'); % Reverse the direction of the x-axis
    grid on
    box on
end

sgtitle('Soledad <0.18 µm 5 Factor Solution, n = 149'); % Set a global title for all subplots


%Join FTIR and PMF
%cd 'D:\EPCAPE Week 100724\100924'
cd 'D:\EPCAPE Correlations'
%ConcT = readtable('EPCAPE_FTIR_Actual_Times_100824.csv');
%Conc_T = readtable('Conc_T_NoHydrates_100924.csv');
Conc_T = readtable('FTIRLibraryReuploadConc072924 - UCSDLibraryUploadBDL=0KeepUnidAlc1AcidSTDRep073024.csv');

cd 'C:\PMF\090825B18Sol'
fid = fopen('samples.txt', 'r');
samplenames = textscan(fid, '%s', 'Delimiter', '\n');
samplenames = samplenames{1};

% Find the matching rows based on FilterName in samplenames
[isMatch, idx] = ismember(samplenames, Conc_T.FilterID);

% Keep only rows that have a match, and rearrange them according to samplenames
Conc_T_Rearrange = Conc_T(idx(isMatch), :);
Conc_T_Rearrange.G_Factor_2 = G_Array(:,1).*5.09;
Conc_T_Rearrange.G_Factor_1 = G_Array(:,1).*5.09.*0;
Conc_T_Rearrange.G_Factor_3 = G_Array(:,1).*0;
Conc_T_Rearrange.G_Factor_4 = G_Array(:,2).*7.48; %STD ON

Conc_18 = Conc_T_Rearrange;
Conc_18 = sortrows(Conc_18, 'Start');
%%
Rename_05_T = renamevars(Conc_05, ...
    {'G_Factor_1','G_Factor_2','G_Factor_3','G_Factor_4'}, ...
    {'FF1', 'FF2', 'Salt', 'BB'});

Rename_18_T = renamevars(Conc_18, ...
    {'G_Factor_1','G_Factor_2','G_Factor_3','G_Factor_4'}, ...
    {'FF1', 'FF2', 'Salt', 'BB'});

Rename_PM1_T = renamevars(Conc_PM1, ...
    {'G_Factor_1','G_Factor_2','G_Factor_3','G_Factor_4'}, ...
    {'FF1', 'FF2', 'Salt', 'BB'});

% === Select and sort ===
varsToUse = {'Start','Stop','Alcohol_Sum_','Alkane','Acid_Sum_','Amine','Carbonyl','FF1','FF2','Salt','BB'};
Simple_05_T  = sortrows(Rename_05_T(:, varsToUse), 'Start');
Simple_18_T  = sortrows(Rename_18_T(:, varsToUse), 'Start');
Simple_PM1_T = sortrows(Rename_PM1_T(:, varsToUse), 'Start');

% === Match rows by datetime ===
[commonTimes, ia_PM1, ia_05] = intersect(Simple_PM1_T.Start, Simple_05_T.Start);
[commonTimes, ia_18, iCommon] = intersect(Simple_18_T.Start, commonTimes);

Simple_PM1_T = Simple_PM1_T(ia_PM1(iCommon), :);
Simple_05_T  = Simple_05_T(ia_05(iCommon), :);
Simple_18_T  = Simple_18_T(ia_18, :);


%%
% List of variables to subtract
% List of variables to subtract
varNames = {'Alcohol_Sum_', 'Alkane', 'Acid_Sum_', 'Amine', 'Carbonyl', ...
            'FF1', 'FF2', 'Salt', 'BB'};

% Initialize output tables with Start and Stop included
SimplePM105_T = Simple_PM1_T(:, [{'Start', 'Stop'}, varNames]);
Simple_0518_T = Simple_05_T(:, [{'Start', 'Stop'}, varNames]);

% Compute differences for each variable
for i = 1:length(varNames)
    var = varNames{i};
    
    % PM1 - 05
    SimplePM105_T.(var) = Simple_PM1_T.(var) - Simple_05_T.(var);
    
    % 05 - 18
    Simple_0518_T.(var) = Simple_05_T.(var) - Simple_18_T.(var);
end


%%
cd 'D:\EPCAPE Correlations'
SEMSAPSdata = load('SEMSAPSAccumulationModeFits022425.mat');
SEMAPSdMdlogDp = SEMSAPSdata.SEMSAPS_dMdlogDp;
SEMSAPSTime = SEMSAPSdata.SEMSAPS_Time;
SEMSDiam = SEMSAPSdata.SEMSAPS_Diameter;
%%
% Preallocate output matrix: one column per interval, one row per bin (66)
numIntervals = height(Simple_PM1_T);
SEMS_RowMeans = NaN(66, numIntervals);  % 66 rows from SEMSAPSdMdlogDp



% Loop through each interval
for i = 1:numIntervals
    startTime = Simple_PM1_T.Start(i);
    stopTime = Simple_PM1_T.Stop(i);

    % Logical index of SEMSTime within interval
    timeMask = SEMSAPSTime >= startTime & SEMSAPSTime <= stopTime;

    % Extract the corresponding SEMS data
    SEMS_subset = SEMAPSdMdlogDp(:, timeMask);

    % Compute the nanmean of each row if subset is not empty
    if ~isempty(SEMS_subset)
        SEMS_RowMeans(:, i) = nanmean(SEMS_subset, 2);
    end
end

% Make sure SEMS_RowMeans is already calculated as shown before

% Create a new figure
figure('Position',[25 25 1200 800]);

% Create the first subplot
subplot(1, 3, 1);  % Or adjust for more subplots later

% Plot SEMSDiam vs the first averaged SEMS column
semilogx(SEMSDiam, SEMS_RowMeans(:,1), 'k-', 'LineWidth', 1.5);

% Add labels and title
xlabel('SEMS Diameter (nm)', 'FontSize', 14);
ylabel('dM/dlogDp', 'FontSize', 14);
title('23 Hr Mean SEMSAPS', 'FontSize', 16);
grid on;
xlim([0.05 1])
%

customColors = [255/255 0 255/255;      % Alcohol - Magenta
                0 0 255/255;            % Alkane - Blue
                255/255 128/255 0;      % Amine - Orange
                0 1 0;                  % Acid - Green
                0 128/255 128/255];     % Carbonyl - Teal where

% New custom colors for subplot 3 and legend
customColors2 = [0 0 0.5;        % Dark Blue
                 0 0.75 1;       % Cyan
                 1 0.08 0.58;    % Hot Pink
                 0.5 0 0.13;     % Dark Red
                 0 0.5 0];       % Dark Green
customcolorslegend2 = customColors2;  % for legend or reference

varOrder = {'Alcohol_Sum_', 'Alkane', 'Acid_Sum_', 'Amine', 'Carbonyl'};

% Variables for subplot 3
varOrder2 = {'FF1', 'FF2', 'Salt', 'BB'};

% Bin edges (microns) same as before
binEdges = [0.05 0.18; 0.18 0.5; 0.5 1];

% Calculate log10 bin widths for dM/dlogDp conversion
logDpWidths = log10(binEdges(:,2)) - log10(binEdges(:,1));

% Assuming i = 1
i = 1;

% Extract mass concentration for first row only, specified variables
bar1Data_1 = table2array(Simple_18_T(i, varOrder));
bar2Data_1 = table2array(Simple_0518_T(i, varOrder));
bar3Data_1 = table2array(SimplePM105_T(i, varOrder));

%Convert mass conc to dM/dlogDp for subplot 1 & 2
bar1Data_1 = bar1Data_1 ./ logDpWidths(1);
bar2Data_1 = bar2Data_1 ./ logDpWidths(2);
bar3Data_1 = bar3Data_1 ./ logDpWidths(3);

% Extract mass concentration for subplot 3 variables
bar1Data_3 = [Simple_18_T{1, varOrder2}];
bar2Data_3 = [Simple_0518_T{1, varOrder2}];
bar3Data_3 = [SimplePM105_T{1, varOrder2}];

% Convert mass conc to dM/dlogDp for subplot 3
bar1Data_3 = bar1Data_3 ./ logDpWidths(1);
bar2Data_3 = bar2Data_3 ./ logDpWidths(2);
bar3Data_3 = bar3Data_3 ./ logDpWidths(3);

% Combine data into matrices for stacked bars
stackedData_1 = [bar1Data_1; bar2Data_1; bar3Data_1];  % first 2 subplots variables
stackedData_3 = [bar1Data_3; bar2Data_3; bar3Data_3];  % new third subplot variables

% X positions and widths for bars
barWidths = diff(binEdges, 1, 2);
barCenters = mean(binEdges, 2);

% Create figure

% Subplot 1 (old, e.g., your existing first subplot code goes here)
% (You can add your first subplot code or leave blank)

% Subplot 2 (your existing stacked bar plot with first variable set)
subplot(1,3,2)
hold on;

for i = 1:3
    h = bar(barCenters(i), stackedData_1(i,:), 'stacked', 'BarWidth', barWidths(i));
    for j = 1:length(h)
        h(j).FaceColor = customColors(j,:);
    end
end

set(gca, 'XScale', 'log')
xticks([0.1 1]);
xticklabels({'10^{-1}', '10^{0}'});
ylabel('dM/dlogD_p (µg/m^3)')
xlabel('Particle Diameter (µm)')
title('Stacked Bar Comparison of PM Sources (dM/dlogDp)')
box on
grid on

% Subplot 3 (new one with FF1, FF2, Salt, BB, Bio)
subplot(1,3,3)
hold on;

for i = 1:3
    h = bar(barCenters(i), stackedData_3(i,:), 'stacked', 'BarWidth', barWidths(i));
    for j = 1:length(h)
        h(j).FaceColor = customColors2(j,:);
    end
end

set(gca, 'XScale', 'log')
xticks([0.1 1]);
xticklabels({'10^{-1}', '10^{0}'});
ylabel('dM/dlogD_p (µg/m^3)')
xlabel('Particle Diameter (µm)')
title('NV PMF')
box on
grid on

% Optionally add legend for subplot 3
legend(varOrder2, 'Location', 'northeastoutside')

% Add sgtitle for start date (assuming Simple_PM1_T.Start exists)
startDateStr = datestr(Simple_PM1_T.Start(1), 'mmm dd, yyyy HH:MM');
sgtitle(['Start Date: ', startDateStr], 'FontSize', 16);

%%
% Preallocate output matrix: one column per interval, one row per bin (66)
numIntervals = height(Simple_PM1_T);
SEMS_RowMeans = NaN(66, numIntervals);  % 66 rows from SEMSAPSdMdlogDp

% Loop through each interval to calculate nanmean of SEMS data in each time window
for i = 1:numIntervals
    startTime = Simple_PM1_T.Start(i);
    stopTime = Simple_PM1_T.Stop(i);

    % Logical index of SEMSAPSTime within interval
    timeMask = SEMSAPSTime >= startTime & SEMSAPSTime <= stopTime;

    % Extract the corresponding SEMS data
    SEMS_subset = SEMAPSdMdlogDp(:, timeMask);

    % Compute the nanmean of each row if subset is not empty
    if ~isempty(SEMS_subset)
        SEMS_RowMeans(:, i) = nanmean(SEMS_subset, 2);
    end
end

% Create a new figure
figure('Position',[25 25 1200 800]);

% Subplot 1: SEMSDiam vs first averaged SEMS column
subplot(1, 3, 1);
semilogx(SEMSDiam, SEMS_RowMeans(:,1), 'k-', 'LineWidth', 1.5);
xlabel('SEMS Diameter (nm)', 'FontSize', 14);
ylabel('dM/dlogDp', 'FontSize', 14);
title('23 Hr Mean SEMSAPS', 'FontSize', 16);
grid on;
xlim([0.05 1]);

% Color schemes
customColors = [255/255 0 255/255;      % Alcohol - Magenta
                0 0 255/255;            % Alkane - Blue
                255/255 128/255 0;      % Amine - Orange
                0 1 0;                  % Acid - Green
                0 128/255 128/255];     % Carbonyl - Teal

customColors2 = [0 0 0.5;        % Dark Blue
                 0 0.75 1;       % Cyan
                 1 0.08 0.58;    % Hot Pink
                 0.5 0 0.13;     % Dark Red
                 0 0.5 0];       % Dark Green
customcolorslegend2 = customColors2;  % for legend

% Variables for subplot 2 and 3
varOrder = {'Alcohol_Sum_', 'Alkane', 'Acid_Sum_', 'Amine', 'Carbonyl'};
varOrder2 = {'FF1', 'FF2', 'Salt', 'BB'};

% Bin edges (microns)
binEdges = [0.05 0.18; 0.18 0.5; 0.5 1];

% Calculate log10 bin widths for dM/dlogDp conversion
logDpWidths = log10(binEdges(:,2)) - log10(binEdges(:,1));

% Use first row only for mass concentration extraction
rowIdx = 1;

% Extract first row for subplot 2 variables and convert mass conc to dM/dlogDp
bar1Data_1 = table2array(Simple_18_T(rowIdx, varOrder)) ./ logDpWidths(1);
bar2Data_1 = table2array(Simple_0518_T(rowIdx, varOrder)) ./ logDpWidths(2);
bar3Data_1 = table2array(SimplePM105_T(rowIdx, varOrder)) ./ logDpWidths(3);

% Extract first row for subplot 3 variables and convert mass conc to dM/dlogDp
bar1Data_3 = table2array(Simple_18_T(rowIdx, varOrder2)) ./ logDpWidths(1);
bar2Data_3 = table2array(Simple_0518_T(rowIdx, varOrder2)) ./ logDpWidths(2);
bar3Data_3 = table2array(SimplePM105_T(rowIdx, varOrder2)) ./ logDpWidths(3);

% Combine into matrices for stacked bars
stackedData_1 = [bar1Data_1; bar2Data_1; bar3Data_1];
stackedData_3 = [bar1Data_3; bar2Data_3; bar3Data_3];

% Bar widths and centers for plotting
barWidths = diff(binEdges, 1, 2);
barCenters = mean(binEdges, 2);

% Subplot 2: stacked bar plot for Alcohol, Alkane, Acid, Amine, Carbonyl
subplot(1,3,2);
hold on;
for i = 1:3
    h = bar(barCenters(i), stackedData_1(i,:), 'stacked', 'BarWidth', barWidths(i));
    for j = 1:length(h)
        h(j).FaceColor = customColors(j,:);
    end
end
set(gca, 'XScale', 'log')
xticks([0.1 1]);
xticklabels({'10^{-1}', '10^{0}'});
ylabel('dM/dlogD_p (µg/m^3)');
xlabel('Particle Diameter (µm)');
title('Stacked Bar Comparison of PM Sources (dM/dlogDp)');
box on;
grid on;

% Subplot 3: stacked bar plot for FF1, FF2, Salt, BB, Bio
subplot(1,3,3);
hold on;
for i = 1:3
    h = bar(barCenters(i), stackedData_3(i,:), 'stacked', 'BarWidth', barWidths(i));
    for j = 1:length(h)
        h(j).FaceColor = customColors2(j,:);
    end
end
set(gca, 'XScale', 'log')
xticks([0.1 1]);
xticklabels({'10^{-1}', '10^{0}'});
ylabel('dM/dlogD_p (µg/m^3)');
xlabel('Particle Diameter (µm)');
title('NV PMF');
box on;
grid on;

% Legend for subplot 3
legend(varOrder2, 'Location', 'northeastoutside');

% Super title with start date from Simple_PM1_T
startDateStr = datestr(Simple_PM1_T.Start(1), 'mmm dd, yyyy HH:MM');
sgtitle(['Start Date: ', startDateStr], 'FontSize', 16);

%%
% Color schemes
customColors = [255/255 0 255/255;      % Alcohol - Magenta
                0 0 255/255;            % Alkane - Blue
                255/255 128/255 0;      % Amine - Orange
                0 1 0;                  % Acid - Green
                0 128/255 128/255];     % Carbonyl - Teal

customColors2 = [0 0 0.5;        % Dark Blue
                 0 0.75 1;       % Cyan
                 1 0.08 0.58;    % Hot Pink
                 0.5 0 0.13;     % Dark Red
                 0 0.5 0];       % Dark Green
customcolorslegend2 = customColors2;  % for legend

% Variables for subplot 2 and 3
varOrder = {'Alcohol_Sum_', 'Alkane', 'Acid_Sum_', 'Amine', 'Carbonyl'};
varOrder2 = {'FF1', 'FF2', 'Salt', 'BB'};

% Bin edges (microns)
binEdges = [0.01 0.18; 0.18 0.5; 0.5 1];

% Calculate log10 bin widths for dM/dlogDp conversion
logDpWidths = log10(binEdges(:,2)) - log10(binEdges(:,1));

% Use i = 1 only
i = 3;

% Extract first row for subplot 2 variables and convert mass conc to dM/dlogDp
bar1Data_1 = table2array(Simple_18_T(i, varOrder)) ./ logDpWidths(1);
bar2Data_1 = table2array(Simple_0518_T(i, varOrder)) ./ logDpWidths(2);
bar3Data_1 = table2array(SimplePM105_T(i, varOrder)) ./ logDpWidths(3);

% Extract first row for subplot 3 variables and convert mass conc to dM/dlogDp
bar1Data_3 = table2array(Simple_18_T(i, varOrder2)) ./ logDpWidths(1);
bar2Data_3 = table2array(Simple_0518_T(i, varOrder2)) ./ logDpWidths(2);
bar3Data_3 = table2array(SimplePM105_T(i, varOrder2)) ./ logDpWidths(3);

% Combine into matrices for stacked bars
stackedData_1 = [bar1Data_1; bar2Data_1; bar3Data_1];
stackedData_3 = [bar1Data_3; bar2Data_3; bar3Data_3];

% Bar widths and centers for plotting
barWidths = diff(binEdges, 1, 2);
barCenters = mean(binEdges, 2);

% Create figure
figure('Position',[25 25 1200 800]);

% Subplot 2: stacked bar plot for Alcohol, Alkane, Acid, Amine, Carbonyl
subplot(1,3,2);
hold on;
for k = 1:3
    h = bar(barCenters(k), stackedData_1(k,:), 'stacked', 'BarWidth', barWidths(k));
    for j = 1:length(h)
        h(j).FaceColor = customColors(j,:);
    end
end
set(gca, 'XScale', 'log')
xticks([0.1 1]);
xticklabels({'10^{-1}', '10^{0}'});
ylabel('');
xlabel('Particle Diameter (µm)');
title('NV OFG');
box on;
grid on;

ylim([0 max(sum(stackedData_1,2))*1.1])  % no negative ymin, 10% headroom

% Subplot 3: stacked bar plot for FF1, FF2, Salt, BB, Bio
subplot(1,3,3);
hold on;
for k = 1:3
    h = bar(barCenters(k), stackedData_3(k,:), 'stacked', 'BarWidth', barWidths(k));
    for j = 1:length(h)
        h(j).FaceColor = customColors2(j,:);
    end
end
set(gca, 'XScale', 'log')
xticks([0.1 1]);
xticklabels({'10^{-1}', '10^{0}'});
ylabel('');
xlabel('Particle Diameter (µm)');
title('NV PMF');
box on;
grid on;

% Legend for subplot 3
legend(varOrder2, 'Location', 'northeastoutside');

% Now calculate SEMS_RowMeans for i=1 interval only
SEMS_RowMeans = NaN(66,1);  % 66 rows from SEMSAPSdMdlogDp

startTime = Simple_PM1_T.Start(i);
stopTime = Simple_PM1_T.Stop(i);

% Logical index of SEMSAPSTime within interval
timeMask = SEMSAPSTime >= startTime & SEMSAPSTime <= stopTime;

% Extract SEMS data subset
SEMS_subset = SEMAPSdMdlogDp(:, timeMask);

% Compute nanmean of each row if subset is not empty
if ~isempty(SEMS_subset)
    SEMS_RowMeans(:,1) = nanmean(SEMS_subset, 2);
end

ylim([0 max(sum(stackedData_3,2))*1.1])  % no negative ymin, 10% headroom

% Subplot 1: SEMSDiam vs first averaged SEMS column for i=1 interval
subplot(1, 3, 1);
semilogx(SEMSDiam, SEMS_RowMeans(:,1), 'k-', 'LineWidth', 1.5);
xlabel('SEMS Diameter (nm)', 'FontSize', 14);
ylabel('dM/dlogDp', 'FontSize', 14);
title('23 Hr Mean SEMS+APS', 'FontSize', 16);
grid on;
xlim([0.05 1]);
% Super title with start date from Simple_PM1_T


sgtitle(['Start Date: ', startDateStr], 'FontSize', 16);


%%
% Change to output directory
cd('D:\EPCAPE Paper Figures 070625\SEMSAPSFigures070925');

% Color schemes
customColors = [255/255 0 255/255;      % Alcohol - Magenta
                0 0 255/255;            % Alkane - Blue
                255/255 128/255 0;      % Amine - Orange
                0 1 0;                  % Acid - Green
                0 128/255 128/255];     % Carbonyl - Teal

customColors2 = [0 0 0.5;        % Dark Blue
                 0 0.75 1;       % Cyan
                 1 0.08 0.58;    % Hot Pink
                 0.5 0 0.13;     % Dark Red
                 0 0.5 0];       % Dark Green

varOrder = {'Alcohol_Sum_', 'Alkane', 'Acid_Sum_', 'Amine', 'Carbonyl'};
varOrder2 = {'FF1', 'FF2', 'Salt', 'BB'};

% Bin edges (microns)
binEdges = [0.01 0.18; 0.18 0.5; 0.5 1];
logDpWidths = log10(binEdges(:,2)) - log10(binEdges(:,1));
barWidths = diff(binEdges, 1, 2);
barCenters = mean(binEdges, 2);

% Loop through all Start/Stop intervals
for i = 1:height(Simple_PM1_T)
    
    % Skip if any required tables have fewer rows
    if i > height(Simple_18_T) || i > height(Simple_0518_T) || i > height(SimplePM105_T)
        continue;
    end

    % Extract data and convert to dM/dlogDp
    bar1Data_1 = table2array(Simple_18_T(i, varOrder)) ./ logDpWidths(1);
    bar2Data_1 = table2array(Simple_0518_T(i, varOrder)) ./ logDpWidths(2);
    bar3Data_1 = table2array(SimplePM105_T(i, varOrder)) ./ logDpWidths(3);
    
    bar1Data_3 = table2array(Simple_18_T(i, varOrder2)) ./ logDpWidths(1);
    bar2Data_3 = table2array(Simple_0518_T(i, varOrder2)) ./ logDpWidths(2);
    bar3Data_3 = table2array(SimplePM105_T(i, varOrder2)) ./ logDpWidths(3);
    
    stackedData_1 = [bar1Data_1; bar2Data_1; bar3Data_1];
    stackedData_3 = [bar1Data_3; bar2Data_3; bar3Data_3];

    % Calculate SEMS mean for this interval
    startTime = Simple_PM1_T.Start(i);
    stopTime = Simple_PM1_T.Stop(i);
    SEMS_RowMeans = NaN(66,1);
    timeMask = SEMSAPSTime >= startTime & SEMSAPSTime <= stopTime;
    SEMS_subset = SEMAPSdMdlogDp(:, timeMask);
    if ~isempty(SEMS_subset)
        SEMS_RowMeans(:,1) = nanmean(SEMS_subset, 2);
    end

    % Start plotting
    figure('Position',[25 25 1200 800]);

    % Subplot 2: stacked bar for OFG
    subplot(1,3,2);
    hold on;
    for k = 1:3
        h = bar(barCenters(k), stackedData_1(k,:), 'stacked', 'BarWidth', barWidths(k));
        for j = 1:length(h)
            h(j).FaceColor = customColors(j,:);
        end
    end
    set(gca, 'XScale', 'log')
    xticks([0.1 1]);
    xticklabels({'10^{-1}', '10^{0}'});
    ylabel('');
    xlabel('Particle Diameter (µm)');
    title('NV OFG');
    box on;
    grid on;
    ylim([0, max(sum(stackedData_1, 2)) + 1]);
    legend(varOrder, 'Location', 'northwest');

    % Subplot 3: stacked bar for PMF
    subplot(1,3,3);
    hold on;
    for k = 1:3
        h = bar(barCenters(k), stackedData_3(k,:), 'stacked', 'BarWidth', barWidths(k));
        for j = 1:length(h)
            h(j).FaceColor = customColors2(j,:);
        end
    end
    set(gca, 'XScale', 'log')
    xticks([0.1 1]);
    xticklabels({'10^{-1}', '10^{0}'});
    ylabel('');
    xlabel('Particle Diameter (µm)');
    title('NV PMF');
    box on;
    grid on;
    ylim([0, max(sum(stackedData_3, 2)) + 1]);

    % Subplot 1: SEMS dM/dlogDp
    subplot(1, 3, 1);
    semilogx(SEMSDiam, SEMS_RowMeans(:,1), 'k-', 'LineWidth', 1.5);
    xlabel('SEMS Diameter (nm)', 'FontSize', 14);
    ylabel('dM/dlogDp', 'FontSize', 14);
    title('23 Hr Mean SEMS+APS', 'FontSize', 16);
    grid on;
    xlim([0.05 1]);

    % Super title
    startDateStr = datestr(startTime, 'mmm dd, yyyy HH:MM');
    sgtitle(['Start Date: ', startDateStr], 'FontSize', 16);

    % Optional: save figure
    % saveas(gcf, ['SizeDist_', datestr(startTime, 'yyyymmdd_HHMM'), '.png'])

end

%%
% Set save directory
saveDir = 'D:\EPCAPE Paper Figures 070625\SEMSAPSFigures070925';
if ~exist(saveDir, 'dir')
    mkdir(saveDir);
end

% Color schemes
customColors = [255/255 0 255/255;      % Alcohol - Magenta
                0 0 255/255;            % Alkane - Blue
                255/255 128/255 0;      % Amine - Orange
                0 1 0;                  % Acid - Green
                0 128/255 128/255];     % Carbonyl - Teal

customColors2 = [0 0 0.5;        % Dark Blue
                 0 0.75 1;       % Cyan
                 1 0.08 0.58;    % Hot Pink
                 0.5 0 0.13;     % Dark Red
                 0 0.5 0];       % Dark Green

% Variables for subplot 2 and 3
varOrder = {'Alcohol_Sum_', 'Alkane', 'Acid_Sum_', 'Amine', 'Carbonyl'};
varOrder2 = {'FF1', 'FF2', 'Salt', 'BB'};

% Bin edges (microns)
binEdges = [0.01 0.18; 0.18 0.5; 0.5 1];
logDpWidths = log10(binEdges(:,2)) - log10(binEdges(:,1));
barWidths = diff(binEdges, 1, 2);
barCenters = mean(binEdges, 2);

% Loop through each time interval
numIntervals = height(Simple_PM1_T);

for i = 1:numIntervals
    % Get Start/Stop time
    startTime = Simple_PM1_T.Start(i);
    stopTime  = Simple_PM1_T.Stop(i);

    % Get bar data and convert to dM/dlogDp
    bar1Data_1 = table2array(Simple_18_T(i, varOrder)) ./ logDpWidths(1);
    bar2Data_1 = table2array(Simple_0518_T(i, varOrder)) ./ logDpWidths(2);
    bar3Data_1 = table2array(SimplePM105_T(i, varOrder)) ./ logDpWidths(3);

    bar1Data_3 = table2array(Simple_18_T(i, varOrder2)) ./ logDpWidths(1);
    bar2Data_3 = table2array(Simple_0518_T(i, varOrder2)) ./ logDpWidths(2);
    bar3Data_3 = table2array(SimplePM105_T(i, varOrder2)) ./ logDpWidths(3);

    stackedData_1 = [bar1Data_1; bar2Data_1; bar3Data_1];
    stackedData_3 = [bar1Data_3; bar2Data_3; bar3Data_3];

    % SEMS data
    timeMask = SEMSAPSTime >= startTime & SEMSAPSTime <= stopTime;
    SEMS_subset = SEMAPSdMdlogDp(:, timeMask);
    SEMS_RowMeans = nanmean(SEMS_subset, 2);

    % Create figure
    figure('Position',[25 25 1200 800]);

    % Subplot 2: NV OFG
    subplot(1,3,2); hold on;
    for k = 1:3
        h = bar(barCenters(k), stackedData_1(k,:), 'stacked', 'BarWidth', barWidths(k));
        for j = 1:length(h)
            h(j).FaceColor = customColors(j,:);
        end
    end
    % Ghost bars for legend
    for j = 1:length(varOrder)
        ghost(j) = bar(nan, nan, 'FaceColor', customColors(j,:));
    end
    legend(ghost, {'Alcohol','Alkane','Acid','Amine','Carbonyl'}, 'Location', 'northeastoutside');

    set(gca, 'XScale', 'log');
    xticks([0.1 1]); xticklabels({'10^{-1}', '10^{0}'});
    xlabel('Particle Diameter (µm)');
    title('NV OFG');
    box on; grid on;
    ylim([0 max(sum(stackedData_1,2))+1]);

    % Subplot 3: NV PMF
    subplot(1,3,3); hold on;
    for k = 1:3
        h = bar(barCenters(k), stackedData_3(k,:), 'stacked', 'BarWidth', barWidths(k));
        for j = 1:length(h)
            h(j).FaceColor = customColors2(j,:);
        end
    end
    for j = 1:length(varOrder2)
        ghost2(j) = bar(nan, nan, 'FaceColor', customColors2(j,:));
    end
    legend(ghost2, varOrder2, 'Location', 'northeastoutside');

    set(gca, 'XScale', 'log');
    xticks([0.1 1]); xticklabels({'10^{-1}', '10^{0}'});
    xlabel('Particle Diameter (µm)');
    title('NV PMF');
    box on; grid on;
    ylim([0 max(sum(stackedData_3,2))+1]);

    % Subplot 1: SEMS
    subplot(1,3,1);
    semilogx(SEMSDiam, SEMS_RowMeans, 'k-', 'LineWidth', 1.5);
    xlabel('SEMS Diameter (nm)', 'FontSize', 14);
    ylabel('dM/dlogDp', 'FontSize', 14);
    title('SEMS+APS Mean', 'FontSize', 16);
    grid on;
    xlim([0.05 1]);

    % Add title and save
    startDateStr = datestr(startTime, 'yyyy-mm-dd_HHMM');
    sgtitle(['Start Date: ', datestr(startTime, 'mmm dd, yyyy HH:MM')], 'FontSize', 16);

    exportgraphics(gcf, fullfile(saveDir, ['SEMSAPS_', startDateStr, '.png']));
    close(gcf)
end


%% Setup
saveDir = 'D:\EPCAPE Paper Figures 070625\SEMSAPSFigures070925';
if ~exist(saveDir, 'dir')
    mkdir(saveDir)
end

customColors = [255/255 0 255/255;      % Alcohol - Magenta
                0 0 255/255;            % Alkane - Blue
                255/255 128/255 0;      % Amine - Orange
                0 1 0;                  % Acid - Green
                0 128/255 128/255];     % Carbonyl - Teal

customColors2 = [0 0 0.5;        % Dark Blue
                 0 0.75 1;       % Cyan
                 1 0.08 0.58;    % Hot Pink
                 0.5 0 0.13;     % Dark Red
                 0 0.5 0];       % Dark Green

varOrder = {'Alcohol_Sum_', 'Alkane', 'Acid_Sum_', 'Amine', 'Carbonyl'};
varOrder2 = {'FF1', 'FF2', 'Salt', 'BB'};
binEdges = [0.01 0.18; 0.18 0.5; 0.5 1];
barWidths = diff(binEdges, 1, 2);
barCenters = mean(binEdges, 2);
logDpWidths = log10(binEdges(:,2)) - log10(binEdges(:,1));

% Loop over each time interval
numIntervals = height(Simple_PM1_T);
for i = 1:numIntervals
    % Start/Stop times
    startTime = Simple_PM1_T.Start(i);
    stopTime = Simple_PM1_T.Stop(i);
    startDateStr = datestr(startTime, 'mmm_dd_yyyy_HH_MM');

    % SEMS: nanmean for interval
    timeMask = SEMSAPSTime >= startTime & SEMSAPSTime <= stopTime;
    SEMS_subset = SEMAPSdMdlogDp(:, timeMask);
    SEMS_RowMeans = NaN(66,1);
    if ~isempty(SEMS_subset)
        SEMS_RowMeans(:,1) = nanmean(SEMS_subset, 2);
    end

    % Extract and convert OFG + PMF to dM/dlogDp
    bar1Data_1 = table2array(Simple_18_T(i, varOrder)) ./ logDpWidths(1);
    bar2Data_1 = table2array(Simple_0518_T(i, varOrder)) ./ logDpWidths(2);
    bar3Data_1 = table2array(SimplePM105_T(i, varOrder)) ./ logDpWidths(3);

    bar1Data_3 = table2array(Simple_18_T(i, varOrder2)) ./ logDpWidths(1);
    bar2Data_3 = table2array(Simple_0518_T(i, varOrder2)) ./ logDpWidths(2);
    bar3Data_3 = table2array(SimplePM105_T(i, varOrder2)) ./ logDpWidths(3);

    stackedData_1 = [bar1Data_1; bar2Data_1; bar3Data_1];
    stackedData_3 = [bar1Data_3; bar2Data_3; bar3Data_3];

    % === FIGURE 1: 3 Subplots ===
    figure('Position', [25 25 1200 800]);

    % Subplot 1: SEMS
    subplot(1,3,1);
    semilogx(SEMSDiam, SEMS_RowMeans, 'k-', 'LineWidth', 1.5);
    xlabel('SEMS Diameter (nm)', 'FontSize', 14);
    ylabel('dM/dlogDp', 'FontSize', 14);
    title('23 Hr Mean SEMS+APS', 'FontSize', 16);
    grid on;
    xlim([0.05 1]);

    % Subplot 2: OFG Bars
    subplot(1,3,2); hold on;
    for k = 1:3
        h = bar(barCenters(k), stackedData_1(k,:), 'stacked', 'BarWidth', barWidths(k));
        for j = 1:length(h)
            h(j).FaceColor = customColors(j,:);
        end
    end
    set(gca, 'XScale', 'log')
    xticks([0.1 1]);
    xticklabels({'10^{-1}', '10^{0}'});
    ylabel('');
    xlabel('Particle Diameter (µm)');
    title('NV OFG');
    box on; grid on;
    ylim([0, max(sum(stackedData_1,2)) + 1]);

    % Ghost bars for legend
    for j = 1:length(varOrder)
        ghostBarOFG(j) = bar(nan, nan, 'FaceColor', customColors(j,:));
    end
    legend(ghostBarOFG, varOrder, 'Location', 'northeastoutside');

    % Subplot 3: PMF Bars
    subplot(1,3,3); hold on;
    for k = 1:3
        h = bar(barCenters(k), stackedData_3(k,:), 'stacked', 'BarWidth', barWidths(k));
        for j = 1:length(h)
            h(j).FaceColor = customColors2(j,:);
        end
    end
    set(gca, 'XScale', 'log')
    xticks([0.1 1]);
    xticklabels({'10^{-1}', '10^{0}'});
    ylabel('');
    xlabel('Particle Diameter (µm)');
    title('NV PMF');
    box on; grid on;
    ylim([0, max(sum(stackedData_3,2)) + 1]);

    for j = 1:length(varOrder2)
        ghostBarPMF(j) = bar(nan, nan, 'FaceColor', customColors2(j,:));
    end
    legend(ghostBarPMF, varOrder2, 'Location', 'northeastoutside');

    sgtitle(['Start Date: ', datestr(startTime, 'mmm dd, yyyy HH:MM')], 'FontSize', 16);

    % Save
    saveName = fullfile(saveDir, ['SEMS_OFG_PMF_', startDateStr, '.png']);
    exportgraphics(gcf, saveName);
    close(gcf);

    % === FIGURE 2: Overlay SEMS + OFG ===
    overlayFig = figure('Position', [50 50 900 600]);
    hold on;

    % Stacked bars: OFG
    for k = 1:3
        h = bar(barCenters(k), stackedData_1(k,:), 'stacked', 'BarWidth', barWidths(k));
        for j = 1:length(h)
            h(j).FaceColor = customColors(j,:);
        end
    end

    % SEMS overlay on right y-axis
    yyaxis right
    semilogx(SEMSDiam, SEMS_RowMeans, 'k-', 'LineWidth', 1.8);
    ylabel('SEMS dM/dlogDp', 'Color', 'k');

    % Axis formatting
    set(gca, 'XScale', 'log');
    xticks([0.1 1]);
    xticklabels({'10^{-1}', '10^{0}'});
    xlabel('Particle Diameter (µm)');
    title('Overlay: SEMS + NV OFG');

    % Left axis label and limit
    yyaxis left
    ylabel('OFG dM/dlogDp (µg/m³)', 'Color', 'k');
    ylim([0, max(sum(stackedData_1,2)) + 1]);

    % Ghosts for legend
    for j = 1:length(varOrder)
        ghostBars(j) = bar(nan, nan, 'FaceColor', customColors(j,:));
    end
    ghostLine = plot(nan, nan, 'k-', 'LineWidth', 1.5);

    % Legend
    legend([ghostBars, ghostLine], [varOrder, {'SEMS'}], 'Location', 'northeastoutside');

    % Save overlay figure
    overlayName = fullfile(saveDir, ['Overlay_SEMS_OFG_', startDateStr, '.png']);
    exportgraphics(overlayFig, overlayName);
    close(overlayFig);
end

%%
%% Setup
saveDir = 'D:\EPCAPE Paper Figures 070625\SEMSAPSFigures070925';
if ~exist(saveDir, 'dir')
    mkdir(saveDir)
end

customColors = [255/255 0 255/255;      % Alcohol - Magenta
                0 0 255/255;            % Alkane - Blue
                255/255 128/255 0;      % Amine - Orange
                0 1 0;                  % Acid - Green
                0 128/255 128/255];     % Carbonyl - Teal

customColors2 = [0 0 0.5;        % Dark Blue
                 0 0.75 1;       % Cyan
                 1 0.08 0.58;    % Hot Pink
                 0.5 0 0.13;     % Dark Red
                 0 0.5 0];       % Dark Green

varOrder = {'Alcohol_Sum_', 'Alkane', 'Acid_Sum_', 'Amine', 'Carbonyl'};
varOrder2 = {'FF1', 'FF2', 'Salt', 'BB'};
binEdges = [0.01 0.18; 0.18 0.5; 0.5 1];
barWidths = diff(binEdges, 1, 2);
barCenters = mean(binEdges, 2);
logDpWidths = log10(binEdges(:,2)) - log10(binEdges(:,1));

numIntervals = height(Simple_PM1_T);
for i = 1:numIntervals
    % Start/Stop times
    startTime = Simple_PM1_T.Start(i);
    stopTime = Simple_PM1_T.Stop(i);
    startDateStr = datestr(startTime, 'mmm_dd_yyyy_HH_MM');

    % SEMS: nanmean for interval
    timeMask = SEMSAPSTime >= startTime & SEMSAPSTime <= stopTime;
    SEMS_subset = SEMAPSdMdlogDp(:, timeMask);
    SEMS_RowMeans = NaN(66,1);
    if ~isempty(SEMS_subset)
        SEMS_RowMeans(:,1) = nanmean(SEMS_subset, 2);
    end

    % Extract and convert OFG + PMF to dM/dlogDp
    bar1Data_1 = table2array(Simple_18_T(i, varOrder)) ./ logDpWidths(1);
    bar2Data_1 = table2array(Simple_0518_T(i, varOrder)) ./ logDpWidths(2);
    bar3Data_1 = table2array(SimplePM105_T(i, varOrder)) ./ logDpWidths(3);

    bar1Data_3 = table2array(Simple_18_T(i, varOrder2)) ./ logDpWidths(1);
    bar2Data_3 = table2array(Simple_0518_T(i, varOrder2)) ./ logDpWidths(2);
    bar3Data_3 = table2array(SimplePM105_T(i, varOrder2)) ./ logDpWidths(3);

    stackedData_1 = [bar1Data_1; bar2Data_1; bar3Data_1];
    stackedData_3 = [bar1Data_3; bar2Data_3; bar3Data_3];

    % === FIGURE 1: 3 Subplots ===
    figure('Position', [25 25 1200 800]);

    % Subplot 1: SEMS
    subplot(1,3,1);
    semilogx(SEMSDiam, SEMS_RowMeans, 'k-', 'LineWidth', 1.5);
    xlabel('SEMS Diameter (nm)', 'FontSize', 14);
    ylabel('dM/dlogDp', 'FontSize', 14);
    title('23 Hr Mean SEMS+APS', 'FontSize', 16);
    grid on;
    xlim([0.05 1]);

    % Subplot 2: OFG Bars
    subplot(1,3,2); hold on;
    for k = 1:3
        h = bar(barCenters(k), stackedData_1(k,:), 'stacked', 'BarWidth', barWidths(k));
        for j = 1:length(h)
            h(j).FaceColor = customColors(j,:);
        end
    end
    set(gca, 'XScale', 'log')
    xticks([0.1 1]);
    xticklabels({'10^{-1}', '10^{0}'});
    ylabel('');
    xlabel('Particle Diameter (µm)');
    title('NV OFG');
    box on; grid on;
    ylim([0, max(sum(stackedData_1,2)) + 1]);

    % Ghost bars for legend (subplot 2)
    for j = 1:length(varOrder)
        ghostBarOFG(j) = bar(nan, nan, 'FaceColor', customColors(j,:));
    end
    legend(ghostBarOFG, {'Alcohol','Alkane','Acid','Amine','Carbonyl'}, 'Location', 'northwest');

    % Subplot 3: PMF Bars
    subplot(1,3,3); hold on;
    for k = 1:3
        h = bar(barCenters(k), stackedData_3(k,:), 'stacked', 'BarWidth', barWidths(k));
        for j = 1:length(h)
            h(j).FaceColor = customColors2(j,:);
        end
    end
    set(gca, 'XScale', 'log')
    xticks([0.1 1]);
    xticklabels({'10^{-1}', '10^{0}'});
    ylabel('');
    xlabel('Particle Diameter (µm)');
    title('NV PMF');
    box on; grid on;
    ylim([0, max(sum(stackedData_3,2)) + 1]);

    for j = 1:length(varOrder2)
        ghostBarPMF(j) = bar(nan, nan, 'FaceColor', customColors2(j,:));
    end
    legend(ghostBarPMF, varOrder2, 'Location', 'northwest');

    sgtitle(['Start Date: ', datestr(startTime, 'mmm dd, yyyy HH:MM')], 'FontSize', 16);

    % Save
    saveName = fullfile(saveDir, ['SEMS_OFG_PMF_', startDateStr, '.png']);
    exportgraphics(gcf, saveName);
    close(gcf);

    % === FIGURE 2: Overlay SEMS + OFG ===
    overlayFig = figure('Position', [50 50 900 600]);
    hold on;

    % Stacked bars: OFG
    for k = 1:3
        h = bar(barCenters(k), stackedData_1(k,:), 'stacked', 'BarWidth', barWidths(k));
        for j = 1:length(h)
            h(j).FaceColor = customColors(j,:);
        end
    end

    % SEMS overlay on right y-axis
    yyaxis right
    semilogx(SEMSDiam, SEMS_RowMeans, 'k-', 'LineWidth', 1.8);
    ylabel('SEMS dM/dlogDp', 'Color', 'k');

    % Axis formatting
    set(gca, 'XScale', 'log');
    xticks([0.1 1]);
    xticklabels({'10^{-1}', '10^{0}'});
    xlabel('Particle Diameter (µm)');
    title('Overlay: SEMS + NV OFG');

    % Left axis label and limit
    yyaxis left
    ylabel('OFG dM/dlogDp (µg/m³)', 'Color', 'k');
    ylim([0, max(sum(stackedData_1,2)) + 1]);

    % Ghosts for legend
    for j = 1:length(varOrder)
        ghostBars(j) = bar(nan, nan, 'FaceColor', customColors(j,:));
    end
    ghostLine = plot(nan, nan, 'k-', 'LineWidth', 1.5);

    % Legend
    legend([ghostBars, ghostLine], [{'Alcohol','Alkane','Acid','Amine','Carbonyl'}, {'SEMS'}], 'Location', 'northwest');

    % Save overlay figure
    overlayName = fullfile(saveDir, ['Overlay_SEMS_OFG_', startDateStr, '.png']);
    exportgraphics(overlayFig, overlayName);
    close(overlayFig);
end














%%
% Extract the factors
G1 = Conc_PM1.G_Factor_1;
G2 = Conc_PM1.G_Factor_2;
G3 = Conc_PM1.G_Factor_3;
G4 = Conc_PM1.G_Factor_4;

% Calculate nanmean of each
meanG1 = nanmean(G1);
meanG2 = nanmean(G2);
meanG3 = nanmean(G3);
meanG4 = nanmean(G4);

% Combine into array
meanArray = [meanG1, meanG2, meanG3, meanG4];

% Normalize to percent (each as % of total)
percentArray = meanArray / sum(meanArray) * 100;

% Sum G_Factor_1 and G_Factor_3 after normalization
sum_G1G3_percent = percentArray(1) + percentArray(3);

% Display results
percentArray
sum_G1G3_percent


%% Figure 5
saveDir = 'D:\EPCAPE Paper Figures 070625\SEMSAPSFigures070925';
if ~exist(saveDir, 'dir')
    mkdir(saveDir)
end

% Custom colors for OFG components
customColors = [255/255 0 255/255;      % Alcohol - Magenta
                0 0 255/255;   
                0 1 0;  % Alkane - Blue
                255/255 128/255 0;      % Amine - Orange                % Acid - Green
                0 128/255 128/255];     % Carbonyl - Teal

% Variables for OFG
varOrder = {'Alcohol_Sum_', 'Alkane', 'Acid_Sum_', 'Amine', 'Carbonyl'};

% Bin edges and widths
binEdges = [0.05 0.18; 0.18 0.5; 0.5 1];
barWidths = diff(binEdges, 1, 2);
barCenters = mean(binEdges, 2);
logDpWidths = log10(binEdges(:,2)) - log10(binEdges(:,1));

% Preallocate
numIntervals = height(Simple_PM1_T);
stackedDataOFG_all = NaN(numIntervals, 3, 5); % interval × bin × species
SEMS_all = NaN(66, numIntervals);             % 66 bins × interval

% Loop over all time intervals
for i = 1:numIntervals
    startTime = Simple_PM1_T.Start(i);
    stopTime  = Simple_PM1_T.Stop(i);

    % SEMS average per interval
    timeMask = SEMSAPSTime >= startTime & SEMSAPSTime <= stopTime;
    SEMS_subset = SEMAPSdMdlogDp(:, timeMask);
    if ~isempty(SEMS_subset)
        SEMS_all(:,i) = nanmean(SEMS_subset, 2);
    end

    % OFG mass concentrations normalized to dM/dlogDp
    bar1Data = table2array(Simple_18_T(i, varOrder))   ./ logDpWidths(1);
    bar2Data = table2array(Simple_0518_T(i, varOrder)) ./ logDpWidths(2);
    bar3Data = table2array(SimplePM105_T(i, varOrder)) ./ logDpWidths(3);
    stackedData = [bar1Data; bar2Data; bar3Data];  % 3 × 5
    stackedDataOFG_all(i,:,:) = stackedData;
end

% Compute campaign averages
SEMSAvgTrace = nanmean(SEMS_all, 2);                     % 66 × 1
SEMSStdTrace = std(SEMS_all, 0, 2, 'omitnan');           % 66 × 1 std dev
stackedAvgOFG = squeeze(nanmean(stackedDataOFG_all, 1)); % 3 × 5

% === Compute error bars (std of sum across species in each bin) ===
stackedSums = squeeze(nansum(stackedDataOFG_all, 3)); % numIntervals × 3
stackedStd  = std(stackedSums, 0, 1, 'omitnan');       % 1 × 3 std dev across time

% === Plotting ===
figure('Position', [100 100 750 600]);
hold on;

% --- Plot shaded gray band FIRST, behind bars ---
upper = SEMSAvgTrace + SEMSStdTrace;
lower = SEMSAvgTrace - SEMSStdTrace;

fill([SEMSDiam; flipud(SEMSDiam)], [lower; flipud(upper)], ...
     [0.5 0.5 0.5], 'FaceAlpha', 0.3, 'EdgeColor', 'none');

% Plot stacked OFG bars
for k = 1:3
    h = bar(barCenters(k), stackedAvgOFG(k,:), 'stacked', 'BarWidth', barWidths(k));
    for j = 1:length(h)
        h(j).FaceColor = customColors(j,:);
    end
end

% Add error bars to top of stacked bars
for k = 1:3
    totalHeight = sum(stackedAvgOFG(k,:)); % stacked total per bin
    errorbar(barCenters(k), totalHeight, stackedStd(k), 'k', ...
        'LineStyle', 'none', 'LineWidth', 1.5, 'CapSize', 8);
end

% Overlay SEMS line (same axis)
plot(SEMSDiam, SEMSAvgTrace, 'k-', 'LineWidth', 2);

% Format axes
set(gca, 'XScale', 'log');
xticks([0.18 0.5 1]);
xticklabels({'0.18', '0.5', '1'});
xlabel('Particle Diameter (µm)', 'FontSize', 16);
ylabel('dM/dlogDp (µg/m^3/log(µm))', 'FontSize', 16);
ylabel('')
% text(0.5, 0.98, ['23-Hour EPCAPE Average' newline 'SEMS+APS & NV OFG'], ...
%     'Units', 'normalized', 'HorizontalAlignment', 'center', ...
%     'VerticalAlignment', 'top', 'FontSize', 16);
xlim([0.05 1]);
ylim([0 14]);

% Define the bar positions and heights
xStarts = [0.05, 0.18, 0.5];
xEnds   = [0.18, 0.5, 1.1];
heights = [1.13, 2.004, 2.09];


for i = 1:length(xStarts)
    rectangle('Position', [xStarts(i), 0, xEnds(i)-xStarts(i), heights(i)], ...
              'FaceColor', 'none', ...         % completely transparent
              'EdgeColor', 'k', ...            % black outline
              'LineStyle', '--', ...
              'LineWidth', 1.5);
end

% Define the bar positions and heights
xStarts = [0.05, 0.18, 0.5];
xEnds   = [0.18, 0.5, 1.1];
heights = [0.96, 3.3, 5.6];


for i = 1:length(xStarts)
    rectangle('Position', [xStarts(i), 0, xEnds(i)-xStarts(i), heights(i)], ...
              'FaceColor', 'none', ...         % completely transparent
              'EdgeColor', 'k', ...            % black outline
              'LineStyle', '-.', ...
              'LineWidth', 1.5);
end

% Create clean legend
legendHandles = [];
for j = 1:5
    ghostBar = bar(NaN, NaN, 'FaceColor', customColors(j,:), 'EdgeColor', 'none');
    legendHandles(end+1) = ghostBar;
end
legendHandles(end+1) = plot(NaN, NaN, 'k-', 'LineWidth', 2);
legendHandles(end+1) = plot(NaN, NaN, 'k-.', 'LineWidth', 2);

legendHandles(end+1) = plot(NaN, NaN, 'k--', 'LineWidth', 2);
legend(legendHandles, {'Alcohol', 'Alkane', 'Acid', 'Amine', 'Carbonyl', 'SEMS+APS','PM','NR OM'}, ...
    'Location', 'northwest', 'FontSize', 16,'box','off');

ylabel('dM/dlogDp (µg/m^3)', 'FontSize', 16);

% Example: add 'a)' to top middle of the current figure
text(0.5, 0.90, 'a)', 'Units', 'normalized', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 16, 'FontWeight', 'bold');


box on;

%% Table S10
% Example inputs
% SEMSAvgTrace = 1x66 dMdlogDp
% SEMSDiam = 1x66 bin midpoints
% SEMSAvgTrace = 1x66 dMdlogDp

bins = {23:41, 42:56, 57:66};
dMdlogDp_mean = zeros(1,length(bins));

for k = 1:length(bins)
    idx = bins{k};
    dMdlogDp_mean(k) = nanmean(SEMSAvgTrace(idx));
end

disp('Nanmean of dMdlogDp per bin:');
disp(dMdlogDp_mean);







%%
% Step 1: Split into three 106x5 arrays
data1 = squeeze(stackedDataOFG_all(:,1,:)); % 106x5
data2 = squeeze(stackedDataOFG_all(:,2,:)); % 106x5
data3 = squeeze(stackedDataOFG_all(:,3,:)); % 106x5

% Step 2: Take column mean of each
mean1 = mean(data1, 1, 'omitnan');
mean2 = mean(data2, 1, 'omitnan');
mean3 = mean(data3, 1, 'omitnan');

% Step 3: Normalize each mean to percent
mean1_pct = mean1 / sum(mean1) * 100;
mean2_pct = mean2 / sum(mean2) * 100;
mean3_pct = mean3 / sum(mean3) * 100;

% Step 4: Combine into one array for display
result = [mean1_pct; mean2_pct; mean3_pct];

% Step 5: Display result
disp('Normalized column means (%):');
disp(result);


%%
% Save figure
saveName = fullfile(saveDir, 'MeanOverlay_SEMS_OFG_AllPeriods.png');
exportgraphics(gcf, saveName);

% Assume SEMSDiam and SEMSAvgTrace are both 66x1 doubles

% Convert diameter to log10 for bin widths
logDp = log10(SEMSDiam);

% Calculate bin widths in log space
dlogDp = diff(logDp);
dlogDp(end+1) = dlogDp(end);  % Extend last bin width to keep array length consistent

% Calculate total mass for each bin (approximate as value * bin width)
mass_per_bin = SEMSAvgTrace .* dlogDp;

% Sum the mass in each range
mass_1_8   = sum(mass_per_bin(2:9));
mass_9_23  = sum(mass_per_bin(10:24));
mass_24_66 = sum(mass_per_bin(1:66));

% Display the results
fprintf('Mass concentration (1:8):   %.3f\n', mass_1_8);
fprintf('Mass concentration (9:23):  %.3f\n', mass_9_23);
fprintf('Mass concentration (24:66): %.3f\n', mass_24_66);

mean_OMsum = nanmean(Conc_PM1.OMsum);
fprintf('Mean OMsum (ignoring NaNs): %.3f\n', mean_OMsum);

% Step 1: Take nanmedian across rows (each time point)
SEMS_median = nanmedian(SEMAPSdMdlogDp, 2);  % Result is 1x87406
%SEMS_median = nanmedian(SEMAPSdMdlogDp, 2);  % Result is 1x87406

% Step 2: Compute log10 diameter and bin widths
logDp = log10(SEMSDiam);
dlogDp = diff(logDp);
dlogDp(end+1) = dlogDp(end);  % Match length to 66 bins

% Step 3: Multiply by bin width for each bin and time point
% Reshape dlogDp for broadcasting (66x1)
mass_per_bin = SEMAPSdMdlogDp .* dlogDp;

% Step 4: Take nanmedian of total mass per time point
total_mass = nanmean(nansum(mass_per_bin, 1));  % scalar

% Display result
fprintf('Total median mass concentration: %.3f\n', total_mass);

% Extract the variables of interest
vars = {'Alcohol_Sum_', 'Alkane', 'Amine', 'Acid_Sum_', 'Carbonyl'};
data = Conc_PM1{:, vars};

% Sum across the columns for each row
row_sums = sum(data, 2, 'omitnan');

% Compute the mean and median of the row sums
mean_val = mean(row_sums, 'omitnan');
median_val = median(row_sums, 'omitnan');

% Display the results
fprintf('Mean of row sums: %.3f\n', mean_val);
fprintf('Median of row sums: %.3f\n', median_val);

% Step 1: Group A = G_Factor_1 + G_Factor_3
groupA = Conc_PM1.G_Factor_1 + Conc_PM1.G_Factor_3;

% Step 2: Mean of Group A
mean_A = mean(groupA, 'omitnan');

% Step 3: Mean of G_Factor_2 and G_Factor_4
mean_G2 = mean(Conc_PM1.G_Factor_2, 'omitnan');
mean_G4 = mean(Conc_PM1.G_Factor_4, 'omitnan');

% Step 4: Normalize all three to percent
total = mean_A + mean_G2 + mean_G4;
percent_A  = (mean_A  / total) * 100;
percent_G2 = (mean_G2 / total) * 100;
percent_G4 = (mean_G4 / total) * 100;

% Step 5: Display
fprintf('Normalized Mean (G1 + G3): %.2f%%\n', percent_A);
fprintf('Normalized Mean G2:        %.2f%%\n', percent_G2);
fprintf('Normalized Mean G4:        %.2f%%\n', percent_G4);

%%
% Make sure SEMSDiam is in consistent units, e.g., micrometers (µm)
% If SEMSDiam is in nanometers (nm), convert to µm:
SEMSDiam_um = SEMSDiam ;

% Calculate log10 of diameter
logDp = log10(SEMSDiam_um);

% Compute delta logDp between bins
delta_logDp = diff(logDp);  % 65x1

% Average SEMSAvgTrace values between adjacent bins to match length
avg_SEMSAvgTrace = (SEMSAvgTrace(1:end-1) + SEMSAvgTrace(2:end)) / 2;

% Calculate total mass concentration (µg/m³)
total_mass_conc = sum(avg_SEMSAvgTrace .* delta_logDp);

%%
check = nanmean(AMSOrganicsMeanCVI);

% Remove NaNs from both variables (pairwise)
%validIdx = ~isnan(AMSOrganicsMeanCVI) & ~isnan(Conc_PM1.OMsum);
x = AMSOrganicsMeanCVI;
y = Conc_PM1.OMsum;

% Perform unpaired (two-sample) t-test
[h, p, ci, stats] = ttest2(x, y);

% Display results
fprintf('Unpaired t-test:\n');
fprintf('t(%d) = %.2f, p = %.3f\n', stats.df, stats.tstat, p);

%%
% Extract the relevant variables
vars = {'Alcohol_Sum_', 'Alkane', 'Acid_Sum_', 'Carbonyl', 'Amine'};

% Compute nanmean of each variable
means = varfun(@nanmean, Conc_PM1, 'InputVariables', vars);

% Sum the means
total_mean_sum = sum(table2array(means));

%%
% Inputs
% SEMSDiam: 66x1 array of diameters
% SEMSStdTrace: 66x1 array of dM/dlogDp (mass per log10 diameter interval)

% Convert to log10 space
logDp = log10(SEMSDiam(:));
dMdlogDp = SEMSStdTrace(:);

% --- Integrate dM/dlogDp over logDp to get total mass concentration in each range ---
massConc_1 = trapz(logDp(1:41), dMdlogDp(1:41));   % 1–41
massConc_2 = trapz(logDp(42:56), dMdlogDp(42:56)); % 42–56
massConc_3 = trapz(logDp(57:66), dMdlogDp(57:66)); % 57–66
massConc_total = trapz(logDp, dMdlogDp);            % 1–66

% --- Compute fractional contributions ---
frac1 = massConc_1 / massConc_total * 100;
frac2 = massConc_2 / massConc_total * 100;
frac3 = massConc_3 / massConc_total * 100;

% --- Display results ---
fprintf('Mass concentration (1–41):  %.4e µg/m³ (%.1f%%)\n', massConc_1, frac1);
fprintf('Mass concentration (42–56): %.4e µg/m³ (%.1f%%)\n', massConc_2, frac2);
fprintf('Mass concentration (57–66): %.4e µg/m³ (%.1f%%)\n', massConc_3, frac3);
fprintf('---------------------------------------------\n');
fprintf('Total mass concentration (1–66): %.4e µg/m³\n', massConc_total);


%%
% --- Inputs (assumed present in workspace) ---
% SEMSDiam        : 66x1 diameters (any length units, consistent)
% SEMSStdTrace    : 66x1 dM/dlogDp  (mass per log10(Dp) interval)
% (if your variable is named SEMSSTdTrace, the code will use it)

% pick the correct dM/dlogDp variable if there are two possible names
if exist('SEMSStdTrace','var') && ~isempty(SEMSStdTrace)
    dMdlogDp = SEMSStdTrace(:);
elseif exist('SEMSSTdTrace','var') && ~isempty(SEMSSTdTrace)
    dMdlogDp = SEMSSTdTrace(:);
else
    error('Neither variable SEMSStdTrace nor SEMSSTdTrace found in workspace.')
end

% ensure diameters vector exists and is column
if ~exist('SEMSDiam','var') || isempty(SEMSDiam)
    error('SEMSDiam not found or empty.')
end
SEMSDiam = SEMSDiam(:);

% remove paired NaNs (safe integration)
valid = ~(isnan(SEMSDiam) | isnan(dMdlogDp));
SEMSDiam = SEMSDiam(valid);
dMdlogDp = dMdlogDp(valid);

% compute log10 diameter
logDp = log10(SEMSDiam);

% check length
if length(logDp) < 66
    warning('After removing NaNs the array length is %d; index ranges will be clipped to available length.', length(logDp));
end

% helper to safely integrate over an index range (clips to available indices)
safeTrapz = @(idxRange) ( ...
    (max(idxRange) <= length(logDp)) ...
      * trapz(logDp(idxRange(1):min(idxRange(2),length(logDp))), dMdlogDp(idxRange(1):min(idxRange(2),length(logDp)))) ...
    + (max(idxRange) > length(logDp)) * trapz(logDp(idxRange(1):length(logDp)), dMdlogDp(idxRange(1):length(logDp))) );

% compute mass concentrations
mc_1_41   = safeTrapz([1,41]);
mc_42_56  = safeTrapz([42,56]);
mc_57_66  = safeTrapz([57,66]);
mc_total  = trapz(logDp, dMdlogDp);

% fractions
pct_1_41  = mc_1_41  / mc_total * 100;
pct_42_56 = mc_42_56 / mc_total * 100;
pct_57_66 = mc_57_66 / mc_total * 100;

% display
fprintf('Mass conc (1–41):   %.6e  (%.2f%% of total)\n', mc_1_41,  pct_1_41);
fprintf('Mass conc (42–56):  %.6e  (%.2f%% of total)\n', mc_42_56, pct_42_56);
fprintf('Mass conc (57–66):  %.6e  (%.2f%% of total)\n', mc_57_66, pct_57_66);
fprintf('Mass conc (1–66):   %.6e  (total)\n', mc_total);

%%
% SEMSDiam = vector of diameters
% SEMSAvgTrace = vector of dMdlogDp

% Precompute delta logDp
dlogDp = diff(log10(SEMSDiam)); % length = N-1

% For bins 1-41
M1 = sum(SEMSAvgTrace(1:40) .* dlogDp(1:40)); % multiply dMdlogDp by bin width

% For bins 42-56
M2 = sum(SEMSAvgTrace(42:55) .* dlogDp(42:55));

% For bins 57-66
M3 = sum(SEMSAvgTrace(57:65) .* dlogDp(57:65));

disp(M1)
disp(M2)
disp(M3)

%%
% SEMSDiam = vector of diameters (length N)
% SEMSAvgTrace = vector of dMdlogDp (length N)

% Compute delta logDp
% SEMSDiam = bin midpoints
% SEMSAvgTrace = dMdlogDp

% Compute bin edges
edges = zeros(length(SEMSDiam)+1,1);
edges(2:end-1) = sqrt(SEMSDiam(1:end-1).*SEMSDiam(2:end));
edges(1) = SEMSDiam(1)^2 / SEMSDiam(2);
edges(end) = SEMSDiam(end)^2 / SEMSDiam(end-1);

% Compute delta logDp
dlogDp = log10(edges(2:end)) - log10(edges(1:end-1));

% Compute mass per bin
M_per_bin = SEMSAvgTrace .* dlogDp;

% Sum for desired ranges
M1 = sum(M_per_bin(1:42));
M2 = sum(M_per_bin(43:57));
M3 = sum(M_per_bin(58:66));

fprintf('Mass concentration Bin1 = %.3f µg/m³\n', M1);
fprintf('Mass concentration Bin2 = %.3f µg/m³\n', M2);
fprintf('Mass concentration Bin3 = %.3f µg/m³\n', M3);


%% Filter data
cd 'D:\EPCAPE Correlations'
T_Conc = readtable('FTIRLibraryReuploadConc072924 - UCSDLibraryUploadBDL=0KeepUnidAlc1AcidSTDRep073024.csv');
T_Conc = readtable('UCSDLibraryFTIRv102125 - -30highlow.csv');

condition1 = T_Conc.x3OFG == 1;           
condition2 = T_Conc.Alkane > 0;           
condition3 = T_Conc.MaintenanceFlag == 0; 
condition4 = T_Conc.FilterMask == 4;      
condition5 = T_Conc.volume > 3;

combinedCondition = condition1 & condition2 & condition3 & condition4 & condition5;
T_Conc = T_Conc(combinedCondition, :);

% Plotting
figure('Position', [100 100 750 600]);
hold on;

varOrder = {'Alcohol_Sum_', 'Alkane', 'Acid_Sum_', 'Amine', 'Carbonyl'};

customColors = [255/255 0 255/255;      % Alcohol - Magenta
                0 0 255/255;            % Alkane - Blue
                0 1 0;                  % Acid - Green
                255/255 128/255 0;      % Amine - Orange
                0 128/255 128/255];     % Carbonyl - Teal

% Step 1: Extract data and calculate nanmean
meanValues = nanmean(T_Conc{:, varOrder}, 1);  % 1x5 vector

% Step 2: Convert to dM/dlogDp
Dp_min = 0.05;
Dp_max = 1;
deltaLogDp = log10(Dp_max) - log10(Dp_min);
dMdlogDpValues = meanValues ./ deltaLogDp;  % 1x5

% Step 3: Plot stacked bar spanning the full bin width
barWidth = 1;               % full width
barCenter = 0.5*(Dp_min+Dp_max);  % center for XData
h = bar(barCenter, dMdlogDpValues, barWidth, 'stacked');



% Apply custom colors
for k = 1:length(h)
    h(k).FaceColor = customColors(k,:);
end

% Step 4: Optional: overlay a rectangle showing the bin
rectangle('Position',[Dp_min, 0, Dp_max-Dp_min, 1.54], ...
          'EdgeColor','k', 'LineStyle','-.','LineWidth',1.5, 'FaceColor','none');

% Compute standard deviation of OMsum in mass concentration
OMsum_std = std(T_Conc.OMsum);

% Plot error bar on top of stacked bar
hold on;
errorbar(0.25, sum(dMdlogDpValues), OMsum_std, 'k', 'LineWidth', 2, 'CapSize', 10);

% Create a dummy dashed line for the legend
h_dummy = plot(nan, nan, 'k-.', 'LineWidth', 1.5);

% Add legend with only this line
legend(h_dummy, 'ACSM', 'Location', 'northwest', 'FontSize', 16, 'Box', 'off');

% Step 5: Axes
xlabel('Particle Diameter (µm)','fontsize',16);
%ylabel('Mean dM/dlogDp (\mug/m^3 per dlogDp)');
%title('Stacked Organic Components (0.05–1 \mum) in dM/dlogDp');
xlim([0.05 1]);
ylim([0 14]);  % slight margin
set(gca,'XScale','log');
%grid on;
box on
xticks([0.00 1]);
xticklabels({'0.00','1'});

% Example: add 'a)' to top middle of the current figure
text(0.5, 0.90, 'b)', 'Units', 'normalized', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 16, 'FontWeight', 'bold');
yticklabels('')

%%
%%

% === Your original setup ===
figure('Position', [100 100 750 600]);
hold on;

varOrder = {'Alcohol_Sum_', 'Alkane', 'Acid_Sum_', 'Amine', 'Carbonyl'};

customColors = [255/255 0 255/255;      % Alcohol - Magenta
                0 0 255/255;            % Alkane - Blue
                0 1 0;                  % Acid - Green
                255/255 128/255 0;      % Amine - Orange
                0 128/255 128/255];     % Carbonyl - Teal

% Step 1: Extract data and calculate nanmean
meanValues = nanmean(T_Conc{:, varOrder}, 1);  % 1x5 vector

% Step 2: Convert to dM/dlogDp
Dp_min = 0.05;
Dp_max = 1;
deltaLogDp = log10(Dp_max) - log10(Dp_min);
dMdlogDpValues = meanValues ./ deltaLogDp;  % 1x5

% Step 3: Plot stacked bar spanning the full bin width
barWidth = 1;               
barCenter = 0.5*(Dp_min+Dp_max);  % center for XData
h = bar(barCenter, dMdlogDpValues, barWidth, 'stacked');

% Apply custom colors
for k = 1:length(h)
    h(k).FaceColor = customColors(k,:);
end

% Step 4: Optional: overlay a rectangle showing the bin
rectangle('Position',[Dp_min, 0, Dp_max-Dp_min, sum(dMdlogDpValues)], ...
          'EdgeColor','k', 'LineStyle','--','LineWidth',1.5, 'FaceColor','none');

% === Add OMsum standard deviation error bar ===
OMsum = sum(Conc_T{:, varOrder}, 2);         % sum over columns (mass concentration)
OMsum_std = nanstd(OMsum);                   % std in mass concentration
dMdlogDpError = OMsum_std / deltaLogDp;      % convert to dM/dlogDp
errorbar(barCenter, sum(dMdlogDpValues), dMdlogDpError, 'k', 'LineWidth', 2, 'CapSize', 10);

% === Axes and labels ===
legend('','','','','','ACSM','','Location', 'northwest', 'FontSize', 16,'box','off')
xlabel('Particle Diameter (µm)','fontsize',16);
xlim([0.05 1]);
ylim([0 14]);  % slight margin
set(gca,'XScale','log');
box on
xticks([0.05 1]);
xticklabels({'0.05','1'});

% Add figure label
text(0.5, 0.90, 'b)', 'Units', 'normalized', 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'bottom', 'FontSize', 16, 'FontWeight', 'bold');


% Step 1: Split into three 106x5 arrays
data1 = squeeze(stackedDataOFG_all(:,1,:)); % 106x5
data2 = squeeze(stackedDataOFG_all(:,2,:)); % 106x5
data3 = squeeze(stackedDataOFG_all(:,3,:)); % 106x5

% Step 2: Take column mean of each
mean1 = mean(data1, 1, 'omitnan');
mean2 = mean(data2, 1, 'omitnan');
mean3 = mean(data3, 1, 'omitnan');

% Step 3: Normalize each mean to percent
mean1_pct = mean1 / sum(mean1) * 100;
mean2_pct = mean2 / sum(mean2) * 100;
mean3_pct = mean3 / sum(mean3) * 100;

% Step 4: Combine into one array for display
result = [mean1_pct; mean2_pct; mean3_pct];

% Step 5: Display result
disp('Normalized column means (%):');
disp(result);

% Save figure
saveName = fullfile(saveDir, 'MeanOverlay_SEMS_OFG_AllPeriods.png');
exportgraphics(gcf, saveName);

% Assume SEMSDiam and SEMSAvgTrace are both 66x1 doubles

% Convert diameter to log10 for bin widths
logDp = log10(SEMSDiam);

% Calculate bin widths in log space
dlogDp = diff(logDp);
dlogDp(end+1) = dlogDp(end);  % Extend last bin width to keep array length consistent

% Calculate total mass for each bin (approximate as value * bin width)
mass_per_bin = SEMSAvgTrace .* dlogDp;

% Sum the mass in each range
mass_1_8   = sum(mass_per_bin(2:9));
mass_9_23  = sum(mass_per_bin(10:24));
mass_24_66 = sum(mass_per_bin(1:66));

% Display the results
fprintf('Mass concentration (1:8):   %.3f\n', mass_1_8);
fprintf('Mass concentration (9:23):  %.3f\n', mass_9_23);
fprintf('Mass concentration (24:66): %.3f\n', mass_24_66);

mean_OMsum = nanmean(Conc_PM1.OMsum);
fprintf('Mean OMsum (ignoring NaNs): %.3f\n', mean_OMsum);

% Step 1: Take nanmedian across rows (each time point)
SEMS_median = nanmedian(SEMAPSdMdlogDp, 1);  % Result is 1x87406

% Step 2: Compute log10 diameter and bin widths
logDp = log10(SEMSDiam);
dlogDp = diff(logDp);
dlogDp(end+1) = dlogDp(end);  % Match length to 66 bins

% Step 3: Multiply by bin width for each bin and time point
% Reshape dlogDp for broadcasting (66x1)
mass_per_bin = SEMAPSdMdlogDp .* dlogDp;

% Step 4: Take nanmedian of total mass per time point
total_mass = nanmedian(nansum(mass_per_bin, 1));  % scalar

% Display result
fprintf('Total median mass concentration: %.3f\n', total_mass);

% Extract the variables of interest
vars = {'Alcohol_Sum_', 'Alkane', 'Amine', 'Acid_Sum_', 'Carbonyl'};
data = Conc_PM1{:, vars};

% Sum across the columns for each row
row_sums = sum(data, 2, 'omitnan');

% Compute the mean and median of the row sums
mean_val = mean(row_sums, 'omitnan');
median_val = median(row_sums, 'omitnan');

% Display the results
fprintf('Mean of row sums: %.3f\n', mean_val);
fprintf('Median of row sums: %.3f\n', median_val);

% Step 1: Group A = G_Factor_1 + G_Factor_3
groupA = Conc_PM1.G_Factor_1 + Conc_PM1.G_Factor_3;

% Step 2: Mean of Group A
mean_A = mean(groupA, 'omitnan');

% Step 3: Mean of G_Factor_2 and G_Factor_4
mean_G2 = mean(Conc_PM1.G_Factor_2, 'omitnan');
mean_G4 = mean(Conc_PM1.G_Factor_4, 'omitnan');

% Step 4: Normalize all three to percent
total = mean_A + mean_G2 + mean_G4;
percent_A  = (mean_A  / total) * 100;
percent_G2 = (mean_G2 / total) * 100;
percent_G4 = (mean_G4 / total) * 100;

% Step 5: Display
fprintf('Normalized Mean (G1 + G3): %.2f%%\n', percent_A);
fprintf('Normalized Mean G2:        %.2f%%\n', percent_G2);
fprintf('Normalized Mean G4:        %.2f%%\n', percent_G4);

% Assuming SEMSAvgTrace = dM/dlogDp (e.g., µg/m³ per log10Dp)
% and SEMSDiam = particle diameter in µm

% Convert to log10 for consistency

logDp = log10(SEMSDiam(1:66));              % take first 65 diameter bins
massDist = SEMSAvgTrace(1:66);              % corresponding mass distribution

% Integrate numerically using the trapezoidal rule
TotalMassConc_65 = trapz(logDp, massDist);

% Save figure
saveName = fullfile(saveDir, 'MeanOverlay_SEMS_OFG_AllPeriods.png');
exportgraphics(gcf, saveName);

% Assume SEMSDiam and SEMSAvgTrace are both 66x1 doubles

% Convert diameter to log10 for bin widths
logDp = log10(SEMSDiam);

% Calculate bin widths in log space
dlogDp = diff(logDp);
dlogDp(end+1) = dlogDp(end);  % Extend last bin width to keep array length consistent

% Calculate total mass for each bin (approximate as value * bin width)
mass_per_bin = SEMSAvgTrace .* dlogDp;

% Sum the mass in each range
mass_1_8   = sum(mass_per_bin(2:9));
mass_9_23  = sum(mass_per_bin(10:24));
mass_24_66 = sum(mass_per_bin(1:66));

% Display the results
fprintf('Mass concentration (1:8):   %.3f\n', mass_1_8);
fprintf('Mass concentration (9:23):  %.3f\n', mass_9_23);
fprintf('Mass concentration (24:66): %.3f\n', mass_24_66);

mean_OMsum = nanmean(Conc_PM1.OMsum);
fprintf('Mean OMsum (ignoring NaNs): %.3f\n', mean_OMsum);

% Step 1: Take nanmedian across rows (each time point)
SEMS_median = nanmedian(SEMAPSdMdlogDp, 2);  % Result is 1x87406
%SEMS_median = nanmedian(SEMAPSdMdlogDp, 2);  % Result is 1x87406

% Step 2: Compute log10 diameter and bin widths
logDp = log10(SEMSDiam);
dlogDp = diff(logDp);
dlogDp(end+1) = dlogDp(end);  % Match length to 66 bins

% Step 3: Multiply by bin width for each bin and time point
% Reshape dlogDp for broadcasting (66x1)
mass_per_bin = SEMAPSdMdlogDp .* dlogDp;

% Step 4: Take nanmedian of total mass per time point
total_mass = nanmean(nansum(mass_per_bin, 1));  % scalar

% Display result
fprintf('Total median mass concentration: %.3f\n', total_mass);

% Extract the variables of interest
vars = {'Alcohol_Sum_', 'Alkane', 'Amine', 'Acid_Sum_', 'Carbonyl'};
data = Conc_PM1{:, vars};

% Sum across the columns for each row
row_sums = sum(data, 2, 'omitnan');

% Compute the mean and median of the row sums
mean_val = mean(row_sums, 'omitnan');
median_val = median(row_sums, 'omitnan');

% Display the results
fprintf('Mean of row sums: %.3f\n', mean_val);
fprintf('Median of row sums: %.3f\n', median_val);

% Step 1: Group A = G_Factor_1 + G_Factor_3
groupA = Conc_PM1.G_Factor_1 + Conc_PM1.G_Factor_3;

% Step 2: Mean of Group A
mean_A = mean(groupA, 'omitnan');

% Step 3: Mean of G_Factor_2 and G_Factor_4
mean_G2 = mean(Conc_PM1.G_Factor_2, 'omitnan');
mean_G4 = mean(Conc_PM1.G_Factor_4, 'omitnan');

% Step 4: Normalize all three to percent
total = mean_A + mean_G2 + mean_G4;
percent_A  = (mean_A  / total) * 100;
percent_G2 = (mean_G2 / total) * 100;
percent_G4 = (mean_G4 / total) * 100;

% Step 5: Display
fprintf('Normalized Mean (G1 + G3): %.2f%%\n', percent_A);
fprintf('Normalized Mean G2:        %.2f%%\n', percent_G2);
fprintf('Normalized Mean G4:        %.2f%%\n', percent_G4);


% Make sure SEMSDiam is in consistent units, e.g., micrometers (µm)
% If SEMSDiam is in nanometers (nm), convert to µm:
SEMSDiam_um = SEMSDiam ;

% Calculate log10 of diameter
logDp = log10(SEMSDiam_um);

% Compute delta logDp between bins
delta_logDp = diff(logDp);  % 65x1

% Average SEMSAvgTrace values between adjacent bins to match length
avg_SEMSAvgTrace = (SEMSAvgTrace(1:end-1) + SEMSAvgTrace(2:end)) / 2;

% Calculate total mass concentration (µg/m³)
total_mass_conc = sum(avg_SEMSAvgTrace .* delta_logDp);


check = nanmean(AMSOrganicsMeanCVI);

% Remove NaNs from both variables (pairwise)
%validIdx = ~isnan(AMSOrganicsMeanCVI) & ~isnan(Conc_PM1.OMsum);
x = AMSOrganicsMeanCVI;
y = Conc_PM1.OMsum;

% Perform unpaired (two-sample) t-test
[h, p, ci, stats] = ttest2(x, y);

% Display results
fprintf('Unpaired t-test:\n');
fprintf('t(%d) = %.2f, p = %.3f\n', stats.df, stats.tstat, p);


% Extract the relevant variables
vars = {'Alcohol_Sum_', 'Alkane', 'Acid_Sum_', 'Carbonyl', 'Amine'};

% Compute nanmean of each variable
means = varfun(@nanmean, Conc_PM1, 'InputVariables', vars);

% Sum the means
total_mean_sum = sum(table2array(means));


% Inputs
% SEMSDiam: 66x1 array of diameters
% SEMSStdTrace: 66x1 array of dM/dlogDp (mass per log10 diameter interval)

% Convert to log10 space
logDp = log10(SEMSDiam(:));
dMdlogDp = SEMSStdTrace(:);

% --- Integrate dM/dlogDp over logDp to get total mass concentration in each range ---
massConc_1 = trapz(logDp(1:41), dMdlogDp(1:41));   % 1–41
massConc_2 = trapz(logDp(42:56), dMdlogDp(42:56)); % 42–56
massConc_3 = trapz(logDp(57:66), dMdlogDp(57:66)); % 57–66
massConc_total = trapz(logDp, dMdlogDp);            % 1–66

% --- Compute fractional contributions ---
frac1 = massConc_1 / massConc_total * 100;
frac2 = massConc_2 / massConc_total * 100;
frac3 = massConc_3 / massConc_total * 100;

% --- Display results ---
fprintf('Mass concentration (1–41):  %.4e µg/m³ (%.1f%%)\n', massConc_1, frac1);
fprintf('Mass concentration (42–56): %.4e µg/m³ (%.1f%%)\n', massConc_2, frac2);
fprintf('Mass concentration (57–66): %.4e µg/m³ (%.1f%%)\n', massConc_3, frac3);
fprintf('---------------------------------------------\n');
fprintf('Total mass concentration (1–66): %.4e µg/m³\n', massConc_total);


% --- Inputs (assumed present in workspace) ---
% SEMSDiam        : 66x1 diameters (any length units, consistent)
% SEMSStdTrace    : 66x1 dM/dlogDp  (mass per log10(Dp) interval)
% (if your variable is named SEMSSTdTrace, the code will use it)

% pick the correct dM/dlogDp variable if there are two possible names
if exist('SEMSStdTrace','var') && ~isempty(SEMSStdTrace)
    dMdlogDp = SEMSStdTrace(:);
elseif exist('SEMSSTdTrace','var') && ~isempty(SEMSSTdTrace)
    dMdlogDp = SEMSSTdTrace(:);
else
    error('Neither variable SEMSStdTrace nor SEMSSTdTrace found in workspace.')
end

% ensure diameters vector exists and is column
if ~exist('SEMSDiam','var') || isempty(SEMSDiam)
    error('SEMSDiam not found or empty.')
end
SEMSDiam = SEMSDiam(:);

% remove paired NaNs (safe integration)
valid = ~(isnan(SEMSDiam) | isnan(dMdlogDp));
SEMSDiam = SEMSDiam(valid);
dMdlogDp = dMdlogDp(valid);

% compute log10 diameter
logDp = log10(SEMSDiam);

% check length
if length(logDp) < 66
    warning('After removing NaNs the array length is %d; index ranges will be clipped to available length.', length(logDp));
end

% helper to safely integrate over an index range (clips to available indices)
safeTrapz = @(idxRange) ( ...
    (max(idxRange) <= length(logDp)) ...
      * trapz(logDp(idxRange(1):min(idxRange(2),length(logDp))), dMdlogDp(idxRange(1):min(idxRange(2),length(logDp)))) ...
    + (max(idxRange) > length(logDp)) * trapz(logDp(idxRange(1):length(logDp)), dMdlogDp(idxRange(1):length(logDp))) );

% compute mass concentrations
mc_1_41   = safeTrapz([1,41]);
mc_42_56  = safeTrapz([42,56]);
mc_57_66  = safeTrapz([57,66]);
mc_total  = trapz(logDp, dMdlogDp);

% fractions
pct_1_41  = mc_1_41  / mc_total * 100;
pct_42_56 = mc_42_56 / mc_total * 100;
pct_57_66 = mc_57_66 / mc_total * 100;

% display
fprintf('Mass conc (1–41):   %.6e  (%.2f%% of total)\n', mc_1_41,  pct_1_41);
fprintf('Mass conc (42–56):  %.6e  (%.2f%% of total)\n', mc_42_56, pct_42_56);
fprintf('Mass conc (57–66):  %.6e  (%.2f%% of total)\n', mc_57_66, pct_57_66);
fprintf('Mass conc (1–66):   %.6e  (total)\n', mc_total);

% SEMSDiam = vector of diameters
% SEMSAvgTrace = vector of dMdlogDp

% Precompute delta logDp
dlogDp = diff(log10(SEMSDiam)); % length = N-1

% For bins 1-41
M1 = sum(SEMSAvgTrace(1:40) .* dlogDp(1:40)); % multiply dMdlogDp by bin width

% For bins 42-56
M2 = sum(SEMSAvgTrace(42:55) .* dlogDp(42:55));

% For bins 57-66
M3 = sum(SEMSAvgTrace(57:65) .* dlogDp(57:65));

disp(M1)
disp(M2)
disp(M3)

% SEMSDiam = vector of diameters (length N)
% SEMSAvgTrace = vector of dMdlogDp (length N)

% Compute delta logDp
% SEMSDiam = bin midpoints
% SEMSAvgTrace = dMdlogDp

% Compute bin edges
edges = zeros(length(SEMSDiam)+1,1);
edges(2:end-1) = sqrt(SEMSDiam(1:end-1).*SEMSDiam(2:end));
edges(1) = SEMSDiam(1)^2 / SEMSDiam(2);
edges(end) = SEMSDiam(end)^2 / SEMSDiam(end-1);

% Compute delta logDp
dlogDp = log10(edges(2:end)) - log10(edges(1:end-1));

% Compute mass per bin
M_per_bin = SEMSAvgTrace .* dlogDp;

% Sum for desired ranges
M1 = sum(M_per_bin(1:42));
M2 = sum(M_per_bin(43:57));
M3 = sum(M_per_bin(58:66));

fprintf('Mass concentration Bin1 = %.3f µg/m³\n', M1);
fprintf('Mass concentration Bin2 = %.3f µg/m³\n', M2);
fprintf('Mass concentration Bin3 = %.3f µg/m³\n', M3);
