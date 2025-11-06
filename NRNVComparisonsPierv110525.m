%Author: Christian Pelayo
%Affiliation: Scripps Institution of Oceanography
%Purpose: Compares NR-NV to Pier NR PMF species and factors
%Makes Table S12 and S13 
%Date Last Edited: 11/05/25

clear
clc
close all

cd 'D:\EPCAPE Correlations'

%T_Conc = readtable('FTIRLibraryReuploadConc072924 - UCSDLibraryUploadBDL=0KeepUnidAlc1AcidSTDRep073024.csv');
T_Conc = readtable('REALUCSDLibraryFTIRv102125 - -30highlow.csv');
TTraj = readtable('EPCAPE_trajectory_cluster_UTC_updated.csv');
%T_Ozone = readtable('Raw_CPC_Ozone_021423_021524_Flagged_100724.csv');
T_APS = readtable('CombinedAPSData.csv');
T_CPC_Ozone = readtable('Minute_Mean_CPC_Ozone_021725.csv');

load('SP2rBCAppended072224.mat')

T_PMF = readtable('PMF (to send) - PMF_Results.csv');
T_PMF = readtable('epcape_pmf_ce.csv')
T_PMF.t_series_utc = datetime(T_PMF.t_series_utc, 'InputFormat', 'MM/dd/yyyy HH:mm:ss');
%T_PMF.t_series_utc = T_PMF.t_series_utc + calyears(2000);


% Variables of interest
vars = {'SVOOA', 'HOA', 'MSA','LVOOA'};

% Preallocate array for means
means = zeros(1, numel(vars));

% Calculate nanmean for each variable
for i = 1:numel(vars)
    means(i) = nanmean(T_PMF.(vars{i}));
end

% Normalize to percent
means_percent = means / sum(means) * 100;

% Display raw nanmean values
disp('Nanmean values:')
disp(array2table(means, 'VariableNames', vars))

% Display normalized percent
disp('Nanmean normalized to %:')
disp(array2table(means_percent, 'VariableNames', vars))

condition1 = T_Conc.x3OFG == 1;          % x3OFG is 1
condition2 = T_Conc.Alkane > 0;          % Alkane is positive
condition3 = T_Conc.MaintenanceFlag == 0; % MaintenanceFlag is 0
condition4 = T_Conc.FilterMask == 4;         % FilterMask is 1
condition5 = T_Conc.volume > 3;
%condition6 = T_Conc.HydrateMask041924 == 0;

combinedCondition = condition1  & condition3 & condition4 & condition5 ;%& condition6;% & condition6; %missing 4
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
TrajSegments = cell(length(T_Conc.Rtart), 1);

Ozone_Time = T_CPC_Ozone.Time_1;
Ozone = T_CPC_Ozone.Ozone_Concentration;
CPC_CN = T_CPC_Ozone.CPC_CN;
CPC_Maintenance_Flag = T_CPC_Ozone.CPC_Maintenance_Flag;
CPC_CN(CPC_Maintenance_Flag ~=0) = NaN;


% Loop through each Rtart and Stop interval
for i = 1:length(T_Conc.Rtart)
    % Find the indices where Traj_Time is between Rtart(i) and Stop(i)
    idx = Traj_Time >= T_Conc.Rtart(i) & Traj_Time <= T_Conc.Stop(i);
    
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

%cd 'C:\PMF\100924UpdatedARMTRAJ15PM1SolMajority58\soln_121'
cd 'C:\PMF\100625PierAmmSub30v2\soln_094'
G_Table = readtable('G_FACTOR.TXT');
F_Table = readtable('F_FACTOR.TXT');
G_Array = table2array(G_Table);
F_Array = table2array(F_Table);

cd 'C:\PMF\100625PierAmmSub30v2'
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
T_Conc.G_Factor_1 = G_Array(:,1).*5.49;
T_Conc.G_Factor_2 = G_Array(:,2).*8.18;
T_Conc.G_Factor_3 = G_Array(:,3).*8.33;
%T_Conc.G_Factor_3 = G_Array(:,3).*10.33; %REGARDING 0.01
T_Conc.G_Factor_4 = G_Array(:,4).*4.32; %UPDATED TO FOUR FACTOR PM1


cd 'D:\EPCAPE Correlations'
%load('AMSJunkedRemoved091724.mat')
%load('EPCAPE_ACSM_CE_Junk_Removed.mat')
%ncdisp('ACSM_CE_corrected_ms.nc')
load('ACSMJunkRemovedAmmoniumFixed10225.mat')

AMSPMF = readtable('_bboa_ - Sheet1.csv');
AMS_PMF_Time = AMSPMF.Time_UTC_;
AMS_PMF_BBOA = AMSPMF.x_bboa_;

AMSOrganicsMeanCVI = ACSMOrganicsJunkRemoved;
AMSChlorideMeanCVI = ACSMAmmoniumJunkRemoved2;
AMSNitrateMeanCVI = ACSMNitrateJunkRemoved;
AMSSulfateMeanCVI = ACSMSulfateJunkRemoved;
AMSTime = ACSMTime;

AMSOrganicsMeanCVI(AMSOrganicsMeanCVI < 0) = NaN;
AMSChlorideMeanCVI(AMSChlorideMeanCVI < 0) = NaN;
AMSNitrateMeanCVI(AMSNitrateMeanCVI < 0) = NaN;
AMSSulfateMeanCVI(AMSSulfateMeanCVI < 0) = NaN;

% % Calculate quartiles
% Q1 = prctile(AMSChlorideMeanCVI, 25);
% Q3 = prctile(AMSChlorideMeanCVI, 75);
% IQR = Q3 - Q1;
% 
% % Define outlier thresholds (commonly 1.5*IQR)
% lowerBound = Q1 - 1.5 * IQR;
% upperBound = Q3 + 1.5 * IQR;
% 
% % Set outliers to NaN
% AMSChlorideMeanCVI(AMSChlorideMeanCVI < lowerBound | AMSChlorideMeanCVI > upperBound) = NaN;

% Set the top 3% of values to NaN
thresh = prctile(AMSOrganicsMeanCVI,97);
%AMSOrganicsMeanCVI(AMSOrganicsMeanCVI > thresh) = NaN;

thresh = prctile(AMSChlorideMeanCVI,97);
AMSChlorideMeanCVI(AMSChlorideMeanCVI > thresh) = NaN;

thresh = prctile(AMSNitrateMeanCVI,97);
AMSNitrateMeanCVI(AMSNitrateMeanCVI > thresh) = NaN;

thresh = prctile(AMSSulfateMeanCVI,97);
AMSSulfateMeanCVI(AMSSulfateMeanCVI > thresh) = NaN;

% AMSOrganicsMeanCVI = ncread('ACSM_CE_corrected_ms.nc','organics');
% AMSChlorideMeanCVI = ncread('ACSM_CE_corrected_ms.nc','ammonium');
% AMSNitrateMeanCVI = ncread('ACSM_CE_corrected_ms.nc','nitrate');
% AMSSulfateMeanCVI = ncread('ACSM_CE_corrected_ms.nc','sulfate');
% AMSTime = ncread('ACSM_CE_corrected_ms.nc','Datetime');
% AMSTime = datetime(AMSTime, 'ConvertFrom', 'posixtime');

% Initialize arrays for storing results
numIntervals = height(T_Conc);
nanmedianValues = NaN(numIntervals, 1);
nanmeanValues = NaN(numIntervals, 1);
AMSChlorideValues = NaN(numIntervals, 1);
AMSNitrateValues = NaN(numIntervals, 1);
RHValues = NaN(numIntervals, 1);
TempValues = NaN(numIntervals, 1);
APSTempValues = NaN(numIntervals, 1);
WSValues = NaN(numIntervals, 1);
AMSSulfateValues = NaN(numIntervals, 1);

PMFMOA = NaN(numIntervals, 1);
PMFMO_OOA = NaN(numIntervals, 1);
PMFMO_ON = NaN(numIntervals, 1);
PMFLO_OOA = NaN(numIntervals, 1);
PMFHOA = NaN(numIntervals, 1);

% Loop through each interval in T_Conc
for i = 1:numIntervals
    % Get the Rtart and Stop times
    RtartTime = T_Conc.Rtart(i);
    stopTime = T_Conc.Stop(i);
    
    % Find indices of ACSMTime within the interval
    intervalIndices = AMSTime >= RtartTime & AMSTime <= stopTime;
    
    % Extract relevant values from ACSMOrganicsJunkRemoved
    relevantValues = AMSOrganicsMeanCVI(intervalIndices);
    AMSChlorideRelevant = AMSChlorideMeanCVI(intervalIndices);
    AMSNitrateRelevant = AMSNitrateMeanCVI(intervalIndices);
    Sulfateloop = AMSSulfateMeanCVI(intervalIndices);

    intervalMetIndices = MetTime >= RtartTime & MetTime <= stopTime;
    
    % Extract relevant values from ACSMOrganicsJunkRemoved
    RHloop = MetRH(intervalMetIndices);
    Temploop = MetTemp(intervalMetIndices);
    WSloop = MetWS(intervalMetIndices);
    
    PMF_Interval = T_PMF.t_series_utc >= RtartTime & T_PMF.t_series_utc <= stopTime;
    T_MOA_loop = T_PMF.MSA(PMF_Interval);
    T_MO_OOA_loop = T_PMF.SVOOA(PMF_Interval);
    T_MO_ON_loop = T_PMF.SVOOA(PMF_Interval);
    T_LO_OOA_loop = T_PMF.LVOOA(PMF_Interval);
    T_HOA_loop = T_PMF.HOA(PMF_Interval);

    % Compute nanmedian and nanmean
    nanmedianValues(i) = nanmedian(relevantValues);
    nanmeanValues(i) = nanmean(relevantValues);
    AMSChlorideValues(i) = nanmedian(AMSChlorideRelevant);
    AMSNitrateValues(i) = nanmedian(AMSNitrateRelevant);
    RHValues(i) = nanmedian(RHloop);
    TempValues(i) = nanmedian(Temploop);
    WSValues(i) = nanmedian(WSloop);
    AMSSulfateValues(i) = nanmedian(Sulfateloop)
    PMFMOA(i) = nanmedian(T_MOA_loop);
    PMFMO_OOA(i) = nanmedian(T_MO_OOA_loop);
    PMFMO_ON(i) = nanmedian(T_MO_ON_loop);
    PMFLO_OOA(i) = nanmedian(T_LO_OOA_loop);
    PMFHOA(i) = nanmedian(T_HOA_loop);

    intervalAPSIndices = APS_Time >= RtartTime & APS_Time <= stopTime;

    APSTempValues(i) = nanmedian(APS_Temp(intervalAPSIndices));

end

% Loop through each interval in T_Conc
for i = 1:numIntervals
    % Get the Rtart and Stop times
    RtartTime = T_Conc.Rtart(i);
    stopTime = T_Conc.Stop(i);
    
    % Find indices of ACSMTime within the interval
    intervalIndices = AMS_PMF_Time >= RtartTime & AMS_PMF_Time <= stopTime;
    
    % Extract relevant values from ACSMOrganicsJunkRemoved
    relevantValues = AMS_PMF_BBOA(intervalIndices);

    
    % Compute nanmedian and nanmean
    nanmedianAMSBBOA(i) = nanmedian(relevantValues);

end

CPCValues = [];
OzoneValues = [];

% Loop through each interval in T_Conc
for i = 1:numIntervals
    % Get the Rtart and Stop times
    RtartTime = T_Conc.Rtart(i);
    stopTime = T_Conc.Stop(i);
    
    % Find indices of ACSMTime within the interval
    intervalIndices = Ozone_Time >= RtartTime & Ozone_Time <= stopTime;
    
    % Extract relevant values from ACSMOrganicsJunkRemoved
    relevantValues1 = Ozone(intervalIndices);
    relevantValues2 = CPC_CN(intervalIndices);

    % Compute nanmedian and nanmean
    OzoneValues(i) = nanmedian(relevantValues1);
    CPCValues(i) = nanmedian(relevantValues2);

end

rBC_datetime = datetime(rBC_time, 'ConvertFrom', 'datenum');
rBCValues = [];

% Loop through each interval in T_Conc
for i = 1:numIntervals
    % Get the Rtart and Stop times
    RtartTime = T_Conc.Rtart(i);
    stopTime = T_Conc.Stop(i);
    
    % Find indices of ACSMTime within the interval
    intervalIndices = rBC_datetime >= RtartTime & rBC_datetime <= stopTime;
    
    % Extract relevant values from ACSMOrganicsJunkRemoved
    relevantValues = rBC_mass(intervalIndices);

    % Compute nanmedian and nanmean
    rBCValues(i) = nanmedian(relevantValues);
end

% OzoneValues = NaN(numIntervals, 1);
% OzoneTime = T_Ozone.Time;
% Ozone = T_Ozone.Ozone_Concentration;
% 
% % Loop through each interval in T_Conc
% for i = 1:numIntervals
%     % Get the Rtart and Stop times
%     RtartTime = T_Conc.Rtart(i)
%     stopTime = T_Conc.Stop(i);
%     
%     % Find indices of ACSMTime within the interval
%     intervalOzoneIndices = OzoneTime >= RtartTime & OzoneTime <= stopTime;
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
T_Conc.CPC = CPCValues';
T_Conc.Ozone = OzoneValues';
T_Conc.rBC = rBCValues';
T_Conc.Chloride = AMSChlorideValues;
T_Conc.Nitrate = AMSNitrateValues;
T_Conc.Sulfate = AMSSulfateValues;
T_Conc.MSA = PMFMOA;
T_Conc.SVOOA = PMFMO_OOA;
T_Conc.SVOOA = PMFMO_ON;
T_Conc.LVOOA = PMFLO_OOA;
T_Conc.HOA = PMFHOA;

% % Calculate the lower and upper quartiles (Q1 and Q3)
% Q1 = prctile(TempValues, 25);  % 25th percentile (lower quartile)
% Q3 = prctile(TempValues, 75);  % 75th percentile (upper quartile)
% 
% % Filter rows based on quartiles
% lower_quartile_idx = TempValues <= Q1;   % Rows in lower quartile
% upper_quartile_idx = TempValues >= Q3;   % Rows in upper quartile
% 
% %Create two separate tables
% % T_Conc_lower = T_Conc(lower_quartile_idx, :); % Rows in lower quartile
% T_Conc = T_Conc(upper_quartile_idx, :); % Rows in upper quartile

% threshold = prctile(T_Conc.G_Factor_3, 75);
% 
% % Filter the table to keep only rows where G_Factor_3 is below the threshold
% T_Conc_Filtered = T_Conc(T_Conc.G_Factor_3 < threshold, :);
%MOA r = 0.53
%MO OOA r = 0.49
%MO ON r = 0.44
%LO OOA r = 0.46
%HOA r = 0.46

% Calculate NaN-means for AMS inorganic species
mean_Chloride = nanmean(T_Conc.Chloride);
mean_Nitrate  = nanmean(T_Conc.Nitrate);
mean_Sulfate  = nanmean(T_Conc.Sulfate);

% Display results
fprintf('NaN-means:\n');
fprintf('Chloride = %.4f\n', mean_Chloride);
fprintf('Nitrate  = %.4f\n', mean_Nitrate);
fprintf('Sulfate  = %.4f\n', mean_Sulfate);

% ARMTRAJ extra code
cd 'D:\EPCAPE Correlations'

TTraj = readtable('EPCAPE_trajectory_cluster_UTC_updated.csv');
Rtart = T_Conc.Rtart;
Stop = T_Conc.Stop;

Traj_Time = TTraj.DatetimeUTC;
Traj = TTraj.ARMTRAJSFC_FT;

% Initialize the cell array to store results
TrajSegments = cell(length(Rtart), 1);

% Loop through each Rtart and Stop interval
for i = 1:length(Rtart)
    % Find the indices where Traj_Time is between Rtart(i) and Stop(i)
    idx = Traj_Time >= Rtart(i) & Traj_Time <= Stop(i);
    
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

T_Conc.ARMTRAJ58 = ARMTRAJ58;
% 
%T_Conc = T_Conc(ARMTRAJ58 == 5, :);
%sgtitle('All Back-Trajectory')
%T_Conc = T_Conc(ARMTRAJ58 == 1|ARMTRAJ58 == 2, :);
% Conc_T3 = Conc_T_Rearrange(ARMTRAJ58 == 3, :);
% Conc_T4 = Conc_T_Rearrange(ARMTRAJ58 == 4, :);
% Conc_T5 = Conc_T_Rearrange(ARMTRAJ58 == 5, :);


cd 'D:\EPCAPE Week 090224\090224'
XRFT = readtable('XRF_data_Idealized_Start.csv');

% Assuming XRFT and PM1TFiltered are your tables
% and their datetime variables are DateTimeRtartUTC and Rtart, respectively

% Convert datetime variables to a common name if necessary
XRFT.Properties.VariableNames{'DateTimeStartUTC'} = 'MatchDateTime';
T_Conc.Properties.VariableNames{'Start'} = 'MatchDateTime';



% Perform the inner join
T_Conc_XRF = innerjoin(XRFT, T_Conc, 'Keys', 'MatchDateTime');
T_Conc_XRF = T_Conc_XRF(T_Conc_XRF.Location == 1,:);
%%
fig = figure('Position',[25 25 1000 1600]);
t = tiledlayout(4, 4);
t.TileSpacing = 'compact';
t.Padding = 'compact';

% Define date range
RtartDate = datetime(2023, 9, 20);
endDate = datetime(2023, 9, 28);

% Create a logical index for rows *within* the unwanted date range
idxRemove = T_Conc.MatchDateTime >= RtartDate & T_Conc.MatchDateTime <= endDate;

% Remove those rows
T_Conc(idxRemove, :) = [];

% Variables of interest
pmf_vars = {'MSA','SVOOA','LVOOA','HOA'}
x = T_Conc.G_Factor_2;

for i = 1:length(pmf_vars)
    tileIdx = (i - 1) * 4 + 1;  % First column
    nexttile(tileIdx);

    y = T_Conc.(pmf_vars{i});
    valid = x > 0.01 & y > 0.01;
    x_valid = x(valid);
    y_valid = y(valid);

    scatter(x_valid, y_valid, 60, 'filled', ...
        'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.3, ...
        'MarkerFaceColor', [0.2 0.2 0.7]);
    hold on; box on; grid on;

    % Fit line
    p = polyfit(x_valid, y_valid, 1);
    x_fit = linspace(min(x_valid), max(x_valid), 100);
    y_fit = polyval(p, x_fit);
    plot(x_fit, y_fit, '--', 'LineWidth', 2, 'Color', [0.2 0.2 0.7]);

    % Correlation
    [R, P] = corrcoef(x_valid, y_valid);

    label_str = strrep(erase(pmf_vars{i}, 'PMF'), '_', ' ');  % Clean label

    % Annotate
    text(0.95, 0.05, ...
        sprintf('%s\nr = %.2f\np = %.2f\nn = %d', ...
        label_str, R(1,2), P(1,2), length(x_valid)), ...
        'Units', 'normalized', ...
        'FontSize', 10, ...
        'Color', [0 0 0], ...
        'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'bottom');

    if i == 1
        title('SC', 'FontSize', 14);
        ylim([0 0.5])
        yticks([0:0.1:0.5])
    end

    if i == 3
        ylabel({'Mass Concentration (µg/m^3)','C-OOA'},'fontsize',14)
    end
    if i == 4
        ylim([0 2.2])
    end  

    if i == 5
        ylim([0 0.8])
    end

    xlim([0 2])
end

% Repeat for second column, G_Factor_3
x = T_Conc.G_Factor_4;
for i = 1:length(pmf_vars)
    tileIdx = (i - 1) * 4 + 2;  % Second column
    nexttile(tileIdx);

    y = T_Conc.(pmf_vars{i});
    valid = x > 0.01 & y > 0.01;
    x_valid = x(valid);
    y_valid = y(valid);

    scatter(x_valid, y_valid, 60, 'filled', ...
        'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.3, ...
        'MarkerFaceColor', [0 0.5 1]);
    hold on; box on; grid on;

    % Fit line
    p = polyfit(x_valid, y_valid, 1);
    x_fit = linspace(min(x_valid), max(x_valid), 100);
    y_fit = polyval(p, x_fit);
    plot(x_fit, y_fit, '--', 'LineWidth', 2, 'Color', [0 0.5 1]);

    % Correlation
    [R, P] = corrcoef(x_valid, y_valid);

    label_str = strrep(erase(pmf_vars{i}, 'PMF'), '_', ' ');  % Clean label

    % Annotate
    text(0.95, 0.05, ...
        sprintf('%s\nr = %.2f\np = %.2f\nn = %d', ...
        label_str, R(1,2), P(1,2), length(x_valid)), ...
        'Units', 'normalized', ...
        'FontSize', 10, ...
        'Color', [0 0 0], ...
        'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'bottom');

    if i == 1
        title('FF', 'FontSize', 14);
        ylim([0 0.5])
        yticks([0:0.1:0.5])
    end

    if i == 4
        ylim([0 2])
    end  

    if i == 5
        ylim([0 0.8])
    end

    xlim([0 3])
end

% Repeat for second column, G_Factor_3
x = T_Conc.G_Factor_1;
for i = 1:length(pmf_vars)
    tileIdx = (i - 1) * 4 + 3;  % Second column
    nexttile(tileIdx);

    y = T_Conc.(pmf_vars{i});
    valid = x > 0.01 & y > 0.01;
    x_valid = x(valid);
    y_valid = y(valid);

    scatter(x_valid, y_valid, 60, 'filled', ...
        'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.3, ...
        'MarkerFaceColor', [1, 0.08, 0.58]);
    hold on; box on; grid on;

    % Fit line
    p = polyfit(x_valid, y_valid, 1);
    x_fit = linspace(min(x_valid), max(x_valid), 100);
    y_fit = polyval(p, x_fit);
    plot(x_fit, y_fit, '--', 'LineWidth', 2, 'Color', [1, 0.08, 0.58]);

    % Correlation
    [R, P] = corrcoef(x_valid, y_valid);

    label_str = strrep(erase(pmf_vars{i}, 'PMF'), '_', ' ');  % Clean label

    % Annotate
    text(0.95, 0.05, ...
        sprintf('%s\nr = %.2f\np = %.2f\nn = %d', ...
        label_str, R(1,2), P(1,2), length(x_valid)), ...
        'Units', 'normalized', ...
        'FontSize', 10, ...
        'Color', [0, 0, 0], ...
        'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'bottom');

    if i == 1
        title('DC', 'FontSize', 14);
        ylim([0 0.5])
        yticks([0:0.1:0.5])
    end

    if i == 3
        ylim([0 3])
    end

    if i == 4
        ylim([0 2])
    end    

    if i == 5
         xh = xlabel({'Mass Concentration (µg/m^3)                                '},'fontsize',14)
         ylim([0 0.8])
    end

    xlim([0 2])
end

% Repeat for second column, G_Factor_3
x = T_Conc.G_Factor_3;
for i = 1:length(pmf_vars)
    tileIdx = (i - 1) * 4 + 4;  % Second column
    nexttile(tileIdx);

    y = T_Conc.(pmf_vars{i});
    valid = x > 0.01 & y > 0.01;
    x_valid = x(valid);
    y_valid = y(valid);

    scatter(x_valid, y_valid, 60, 'filled', ...
        'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.3, ...
        'MarkerFaceColor', [0.5, 0, 0.13]);
    hold on; box on; grid on;

    % Fit line
    p = polyfit(x_valid, y_valid, 1);
    x_fit = linspace(min(x_valid), max(x_valid), 100);
    y_fit = polyval(p, x_fit);
    plot(x_fit, y_fit, '--', 'LineWidth', 2, 'Color', [0.5, 0, 0.13]);

    % Correlation
    [R, P] = corrcoef(x_valid, y_valid);

    label_str = strrep(erase(pmf_vars{i}, 'PMF'), '_', ' ');  % Clean label

    % Annotate
    text(0.95, 0.05, ...
        sprintf('%s\nr = %.2f\np = %.2f\nn = %d', ...
        label_str, R(1,2), P(1,2), length(x_valid)), ...
        'Units', 'normalized', ...
        'FontSize', 10, ...
        'Color', [0, 0, 0], ...
        'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'bottom');

    if i == 1
        title('BB', 'FontSize', 14);
        ylim([0 0.5])
        yticks([0:0.1:0.5])
    end



    if i == 4
        ylim([0 2])
    end    

    if i == 5
        ylim([0 0.8])
    end

        xlim([0 2])
end

%
% Remove y-ticks for specific tiles
ytileIdx = [2, 3, 4, 6, 7, 8, 10, 11, 12, 14, 15, 16];
for k = ytileIdx
    ax = nexttile(k);
    ax.YTickLabels = [];
end

% Remove x-ticks for specific tiles
xtileIdx = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12];
for k = xtileIdx
    ax = nexttile(k);
    ax.XTickLabels = [];
end

nexttile(1)
ylabel('MSA','fontsize',14)
nexttile(5)
ylabel('SVOOA','fontsize',14)
nexttile(9)
ylabel('LVOOA','fontsize',14)
nexttile(13)
ylabel('HOA','fontsize',14)

%pmf_vars = {'MSA','SVOOA','LVOOA','HOA'}

%% Table S13
% Define NR factors
vars = {'MSA','SVOOA','LVOOA','HOA'}
titles = {'MSA', 'SVOOA', 'LVOOA', 'HOA'};

nVars = numel(vars);

figure('Position', [50 50 1400 1200])  % square layout
t = tiledlayout(nVars, nVars, 'TileSpacing', 'compact', 'Padding', 'compact');

for i = 1:nVars
    for j = 1:nVars
        nexttile((i-1)*nVars + j)
        
        if i == j
            % Diagonal: just show the variable name
            text(0.5, 0.5, titles{i}, ...
                'Units', 'normalized', ...
                'HorizontalAlignment', 'center', ...
                'VerticalAlignment', 'middle', ...
                'FontSize', 14, 'FontWeight', 'bold');
            axis off
        else
            % Extract data
            x = T_Conc.(vars{j});
            y = T_Conc.(vars{i});

            % Filter out bad values
            idx = x < 0.01 | y < 0.01;
            x(idx) = NaN;
            y(idx) = NaN;

            nanIdx = isnan(x) | isnan(y);
            x = x(~nanIdx);
            y = y(~nanIdx);

            % Scatter
            scatter(x, y, 30, 'filled', ...
                'MarkerFaceAlpha', 0.4, ...
                'MarkerEdgeAlpha', 0.2, ...
                'MarkerFaceColor', [0 0 0]);
            hold on; box on; grid on;

            % Fit regression
            if numel(x) > 2
                p = polyfit(x, y, 1);
                x_fit = linspace(min(x), max(x), 100);
                y_fit = polyval(p, x_fit);
                plot(x_fit, y_fit, '--', 'LineWidth', 1.5, 'Color', [0 0 0]);

                % Correlation stats
                [R, P] = corrcoef(x, y);
                text(0.95, 0.05, ...
                    sprintf('r=%.2f\np=%.2f', R(1,2), P(1,2)), ...
                    'Units', 'normalized', ...
                    'FontSize', 10, ...
                    'Color', [0 0 0], ...
                    'HorizontalAlignment', 'right', ...
                    'VerticalAlignment', 'bottom');
            end
        end

        % Axis labels only on left column and bottom row
        if j == 1 && i ~= j
            ylabel(titles{i}, 'FontSize', 12)
        else
            ylabel('')
        end
        if i == nVars && i ~= j
            xlabel(titles{j}, 'FontSize', 12)
        else
            xlabel('')
        end
    end
end


%% Table S12
figure('Position',[25 25 1800 300])
% Define x and y
% Replace zeros with NaN in x
x = T_Conc.G_Factor_1;
x(x < 0.01) = NaN;
% Calculate y again (just for clarity here)
y = T_Conc.nanmedianOrganics - T_Conc.OMsum;

% Identify invalid indices in x or y
nanIdx = isnan(x) | isnan(y);

excludeIdx = nanIdx;

% Keep only valid x and y
x = x(~excludeIdx);
y = y(~excludeIdx);



% Plot the data
subplot(1,4,1)
scatter(x, y, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
ylabel('<1 µm NR Organics - NV OM (µg/m^3)','fontsize',10);
xlabel('MSA', 'FontSize', 16);
hold on;
box on;
grid on;

% Fit a line to the data
p = polyfit(x, y, 1);  % Linear fit
yfit = polyval(p, x);

% Plot the line of best fit
plot(x, yfit, '-k', 'LineWidth', 2);
hold off;

% Calculate the correlation coefficient and p-value
[R, P] = corrcoef(x, y);
correlation_coefficient = round(R(1, 2), 2);
p_value = round(P(1, 2), 2);
n_value = length(x);

% Create the title string
title_str = strcat('r=', num2str(correlation_coefficient), ...
                   ', p=', num2str(p_value), ...
                   ', n=', num2str(n_value));

% Add the stats text inside the figure
text(0.05, 1, title_str, 'Units', 'normalized', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 12);

% Optional: Adjust y limits if you want (modify or remove as needed)
%ylim([0.1 0.5]);

% Replace zeros with NaN in x
x = T_Conc.G_Factor_2;
x(x < 0.01) = NaN;
% Calculate y again (just for clarity here)
y = T_Conc.nanmedianOrganics - T_Conc.OMsum;

% Identify invalid indices in x or y
nanIdx = isnan(x) | isnan(y);

excludeIdx = nanIdx;

% Keep only valid x and y
x = x(~excludeIdx);
y = y(~excludeIdx);


% Plot the data
subplot(1,4,2)
scatter(x, y, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('<1 µm NR Organics - NV OM (µg/m^3)','fontsize',10);
xlabel('SVOOA', 'FontSize', 16);
hold on;
box on;
grid on;

% Fit a line to the data
p = polyfit(x, y, 1);  % Linear fit
yfit = polyval(p, x);

% Plot the line of best fit
plot(x, yfit, '-k', 'LineWidth', 2);
hold off;

% Calculate the correlation coefficient and p-value
[R, P] = corrcoef(x, y);
correlation_coefficient = round(R(1, 2), 2);
p_value = round(P(1, 2), 2);
n_value = length(x);

% Create the title string
title_str = strcat('r=', num2str(correlation_coefficient), ...
                   ', p=', num2str(p_value), ...
                   ', n=', num2str(n_value));

% Add the stats text inside the figure
text(0.05, 1, title_str, 'Units', 'normalized', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 12);

% Optional: Adjust y limits if you want (modify or remove as needed)
%ylim([0.1 0.5]);

x = T_Conc.G_Factor_3;
x(x < 0.01) = NaN;
% Calculate y again (just for clarity here)
y = T_Conc.nanmedianOrganics - T_Conc.OMsum;

% Identify invalid indices in x or y
nanIdx = isnan(x) | isnan(y);

excludeIdx = nanIdx;

% Keep only valid x and y
x = x(~excludeIdx);
y = y(~excludeIdx);


% Plot the data
subplot(1,4,3)
scatter(x, y, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('<1 µm NR Organics - NV OM (µg/m^3)','fontsize',10);
xlabel('LVOOA', 'FontSize', 16);
hold on;
box on;
grid on;

% Fit a line to the data
p = polyfit(x, y, 1);  % Linear fit
yfit = polyval(p, x);

% Plot the line of best fit
plot(x, yfit, '-k', 'LineWidth', 2);
hold off;

% Calculate the correlation coefficient and p-value
[R, P] = corrcoef(x, y);
correlation_coefficient = round(R(1, 2), 2);
p_value = round(P(1, 2), 2);
n_value = length(x);

% Create the title string
title_str = strcat('r=', num2str(correlation_coefficient), ...
                   ', p=', num2str(p_value), ...
                   ', n=', num2str(n_value));

% Add the stats text inside the figure
text(0.05, 1, title_str, 'Units', 'normalized', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 12);

% Optional: Adjust y limits if you want (modify or remove as needed)
%ylim([0.1 0.5]);


x = T_Conc.G_Factor_4;
x(x < 0.01) = NaN;
% Calculate y again (just for clarity here)
y = T_Conc.nanmedianOrganics - T_Conc.OMsum;

% Identify invalid indices in x or y
nanIdx = isnan(x) | isnan(y);

excludeIdx = nanIdx;

% Keep only valid x and y
x = x(~excludeIdx);
y = y(~excludeIdx);


% Plot the data
subplot(1,4,4)
scatter(x, y, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('<1 µm NR Organics - NV OM (µg/m^3)','fontsize',10);
xlabel('HOA', 'FontSize', 16);
hold on;
box on;
grid on;

% Fit a line to the data
p = polyfit(x, y, 1);  % Linear fit
yfit = polyval(p, x);

% Plot the line of best fit
plot(x, yfit, '-k', 'LineWidth', 2);
hold off;

% Calculate the correlation coefficient and p-value
[R, P] = corrcoef(x, y);
correlation_coefficient = round(R(1, 2), 2);
p_value = round(P(1, 2), 2);
n_value = length(x);

% Create the title string
title_str = strcat('r=', num2str(correlation_coefficient), ...
                   ', p=', num2str(p_value), ...
                   ', n=', num2str(n_value));

% Add the stats text inside the figure
text(0.05, 1, title_str, 'Units', 'normalized', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 12);

% Optional: Adjust y limits if you want (modify or remove as needed)
%ylim([0.1 0.5]);

%% Table S12
figure('Position',[25 25 1800 300])
% Define x and y
% Replace zeros with NaN in x
x = T_Conc.MSA;
x(x < 0.01) = NaN;
% Calculate y again (just for clarity here)
y = T_Conc.nanmedianOrganics - T_Conc.OMsum;

% Identify invalid indices in x or y
nanIdx = isnan(x) | isnan(y);

excludeIdx = nanIdx;

% Keep only valid x and y
x = x(~excludeIdx);
y = y(~excludeIdx);



% Plot the data
subplot(1,4,1)
scatter(x, y, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
ylabel('<1 µm NR Organics - NV OM (µg/m^3)','fontsize',10);
xlabel('MSA', 'FontSize', 16);
hold on;
box on;
grid on;

% Fit a line to the data
p = polyfit(x, y, 1);  % Linear fit
yfit = polyval(p, x);

% Plot the line of best fit
plot(x, yfit, '-k', 'LineWidth', 2);
hold off;

% Calculate the correlation coefficient and p-value
[R, P] = corrcoef(x, y);
correlation_coefficient = round(R(1, 2), 2);
p_value = round(P(1, 2), 2);
n_value = length(x);

% Create the title string
title_str = strcat('r=', num2str(correlation_coefficient), ...
                   ', p=', num2str(p_value), ...
                   ', n=', num2str(n_value));

% Add the stats text inside the figure
text(0.05, 1, title_str, 'Units', 'normalized', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 12);

% Optional: Adjust y limits if you want (modify or remove as needed)
%ylim([0.1 0.5]);

% Replace zeros with NaN in x
x = T_Conc.SVOOA;
x(x < 0.01) = NaN;
% Calculate y again (just for clarity here)
y = T_Conc.nanmedianOrganics - T_Conc.OMsum;

% Identify invalid indices in x or y
nanIdx = isnan(x) | isnan(y);

excludeIdx = nanIdx;

% Keep only valid x and y
x = x(~excludeIdx);
y = y(~excludeIdx);


% Plot the data
subplot(1,4,2)
scatter(x, y, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('<1 µm NR Organics - NV OM (µg/m^3)','fontsize',10);
xlabel('SVOOA', 'FontSize', 16);
hold on;
box on;
grid on;

% Fit a line to the data
p = polyfit(x, y, 1);  % Linear fit
yfit = polyval(p, x);

% Plot the line of best fit
plot(x, yfit, '-k', 'LineWidth', 2);
hold off;

% Calculate the correlation coefficient and p-value
[R, P] = corrcoef(x, y);
correlation_coefficient = round(R(1, 2), 2);
p_value = round(P(1, 2), 2);
n_value = length(x);

% Create the title string
title_str = strcat('r=', num2str(correlation_coefficient), ...
                   ', p=', num2str(p_value), ...
                   ', n=', num2str(n_value));

% Add the stats text inside the figure
text(0.05, 1, title_str, 'Units', 'normalized', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 12);

% Optional: Adjust y limits if you want (modify or remove as needed)
%ylim([0.1 0.5]);

x = T_Conc.LVOOA;
x(x < 0.01) = NaN;
% Calculate y again (just for clarity here)
y = T_Conc.nanmedianOrganics - T_Conc.OMsum;

% Identify invalid indices in x or y
nanIdx = isnan(x) | isnan(y);

excludeIdx = nanIdx;

% Keep only valid x and y
x = x(~excludeIdx);
y = y(~excludeIdx);


% Plot the data
subplot(1,4,3)
scatter(x, y, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('<1 µm NR Organics - NV OM (µg/m^3)','fontsize',10);
xlabel('LVOOA', 'FontSize', 16);
hold on;
box on;
grid on;

% Fit a line to the data
p = polyfit(x, y, 1);  % Linear fit
yfit = polyval(p, x);

% Plot the line of best fit
plot(x, yfit, '-k', 'LineWidth', 2);
hold off;

% Calculate the correlation coefficient and p-value
[R, P] = corrcoef(x, y);
correlation_coefficient = round(R(1, 2), 2);
p_value = round(P(1, 2), 2);
n_value = length(x);

% Create the title string
title_str = strcat('r=', num2str(correlation_coefficient), ...
                   ', p=', num2str(p_value), ...
                   ', n=', num2str(n_value));

% Add the stats text inside the figure
text(0.05, 1, title_str, 'Units', 'normalized', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 12);

% Optional: Adjust y limits if you want (modify or remove as needed)
%ylim([0.1 0.5]);


x = T_Conc.HOA;
x(x < 0.01) = NaN;
% Calculate y again (just for clarity here)
y = T_Conc.nanmedianOrganics - T_Conc.OMsum;

% Identify invalid indices in x or y
nanIdx = isnan(x) | isnan(y);

excludeIdx = nanIdx;

% Keep only valid x and y
x = x(~excludeIdx);
y = y(~excludeIdx);


% Plot the data
subplot(1,4,4)
scatter(x, y, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('<1 µm NR Organics - NV OM (µg/m^3)','fontsize',10);
xlabel('HOA', 'FontSize', 16);
hold on;
box on;
grid on;

% Fit a line to the data
p = polyfit(x, y, 1);  % Linear fit
yfit = polyval(p, x);

% Plot the line of best fit
plot(x, yfit, '-k', 'LineWidth', 2);
hold off;

% Calculate the correlation coefficient and p-value
[R, P] = corrcoef(x, y);
correlation_coefficient = round(R(1, 2), 2);
p_value = round(P(1, 2), 2);
n_value = length(x);

% Create the title string
title_str = strcat('r=', num2str(correlation_coefficient), ...
                   ', p=', num2str(p_value), ...
                   ', n=', num2str(n_value));

% Add the stats text inside the figure
text(0.05, 1, title_str, 'Units', 'normalized', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 12);

% Optional: Adjust y limits if you want (modify or remove as needed)
%ylim([0.1 0.5]);

%% Table S12
figure('Position',[25 25 1800 300])
% Define x and y
% Replace zeros with NaN in x
x = T_Conc.Nitrate;
x(x < 0.05) = NaN;
% Calculate y again (just for clarity here)
y = T_Conc.nanmedianOrganics - T_Conc.OMsum;

% Identify invalid indices in x or y
nanIdx = isnan(x) | isnan(y);

excludeIdx = nanIdx;

% Keep only valid x and y
x = x(~excludeIdx);
y = y(~excludeIdx);



% Plot the data
subplot(1,3,1)
scatter(x, y, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
ylabel('<1 µm NR Organics - NV OM (µg/m^3)','fontsize',10);
xlabel('Nitrate', 'FontSize', 16);
hold on;
box on;
grid on;

% Fit a line to the data
p = polyfit(x, y, 1);  % Linear fit
yfit = polyval(p, x);

% Plot the line of best fit
plot(x, yfit, '-k', 'LineWidth', 2);
hold off;

% Calculate the correlation coefficient and p-value
[R, P] = corrcoef(x, y);
correlation_coefficient = round(R(1, 2), 2);
p_value = round(P(1, 2), 2);
n_value = length(x);

% Create the title string
title_str = strcat('r=', num2str(correlation_coefficient), ...
                   ', p=', num2str(p_value), ...
                   ', n=', num2str(n_value));

% Add the stats text inside the figure
text(0.05, 1, title_str, 'Units', 'normalized', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 12);

% Optional: Adjust y limits if you want (modify or remove as needed)
%ylim([0.1 0.5]);

% Replace zeros with NaN in x
x = T_Conc.Chloride;
x(x < 0.01) = NaN;
% Calculate y again (just for clarity here)
y = T_Conc.nanmedianOrganics - T_Conc.OMsum;

% Identify invalid indices in x or y
nanIdx = isnan(x) | isnan(y);

excludeIdx = nanIdx;

% Keep only valid x and y
x = x(~excludeIdx);
y = y(~excludeIdx);


% Plot the data
subplot(1,3,2)
scatter(x, y, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('<1 µm NR Organics - NV OM (µg/m^3)','fontsize',10);
xlabel('Ammonium', 'FontSize', 16);
hold on;
box on;
grid on;

% Fit a line to the data
p = polyfit(x, y, 1);  % Linear fit
yfit = polyval(p, x);

% Plot the line of best fit
plot(x, yfit, '-k', 'LineWidth', 2);
hold off;

% Calculate the correlation coefficient and p-value
[R, P] = corrcoef(x, y);
correlation_coefficient = round(R(1, 2), 2);
p_value = round(P(1, 2), 2);
n_value = length(x);

% Create the title string
title_str = strcat('r=', num2str(correlation_coefficient), ...
                   ', p=', num2str(p_value), ...
                   ', n=', num2str(n_value));

% Add the stats text inside the figure
text(0.05, 1, title_str, 'Units', 'normalized', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 12);

% Optional: Adjust y limits if you want (modify or remove as needed)
%ylim([0.1 0.5]);

x = T_Conc.Sulfate;
x(x < 0.01) = NaN;
% Calculate y again (just for clarity here)
y = T_Conc.nanmedianOrganics - T_Conc.OMsum;

% Identify invalid indices in x or y
nanIdx = isnan(x) | isnan(y);

excludeIdx = nanIdx;

% Keep only valid x and y
x = x(~excludeIdx);
y = y(~excludeIdx);


% Plot the data
subplot(1,3,3)
scatter(x, y, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('<1 µm NR Organics - NV OM (µg/m^3)','fontsize',10);
xlabel('Sulfate', 'FontSize', 16);
hold on;
box on;
grid on;

% Fit a line to the data
p = polyfit(x, y, 1);  % Linear fit
yfit = polyval(p, x);

% Plot the line of best fit
plot(x, yfit, '-k', 'LineWidth', 2);
hold off;

% Calculate the correlation coefficient and p-value
[R, P] = corrcoef(x, y);
correlation_coefficient = round(R(1, 2), 2);
p_value = round(P(1, 2), 2);
n_value = length(x);

% Create the title string
title_str = strcat('r=', num2str(correlation_coefficient), ...
                   ', p=', num2str(p_value), ...
                   ', n=', num2str(n_value));

% Add the stats text inside the figure
text(0.05, 1, title_str, 'Units', 'normalized', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 12);

% Optional: Adjust y limits if you want (modify or remove as needed)
%ylim([0.1 0.5]);

%%
figure()
% Define variable names
xVars = {'Chloride', 'Nitrate', 'Sulfate'};
yVars = {'MSA', 'SVOOA', 'LVOOA', 'HOA'};

% Create tiled layout (rows = yVars, columns = xVars)
tiledlayout(length(yVars), length(xVars), 'TileSpacing', 'compact', 'Padding', 'compact');

for i = 1:length(yVars)      % rows (y variables)
    for j = 1:length(xVars)  % columns (x variables)
        nexttile((i-1)*length(xVars) + j);
        
        % Extract data
        x = T_Conc.(xVars{j});
        y = T_Conc.(yVars{i});
        
        % Remove NaNs
        valid = ~isnan(x) & ~isnan(y);
        x = x(valid);
        y = y(valid);
        
        % Scatter plot
        scatter(x, y, 15, 'k', 'filled', 'MarkerFaceAlpha', 0.5); hold on;
        
        % Line of best fit
        p = polyfit(x, y, 1);
        xfit = linspace(min(x), max(x), 100);
        yfit = polyval(p, xfit);
        plot(xfit, yfit, 'r', 'LineWidth', 1.2);
        
        % Correlation
        [r, pval] = corr(x, y, 'rows', 'complete');
        
        % Text in top-left
        text(0.05, 0.9, sprintf('r = %.2f\np = %.3f', r, pval), ...
            'Units', 'normalized', 'FontSize', 8, 'HorizontalAlignment', 'left');
        
        % Label axes
        if i == length(yVars)  % bottom row → x labels
            xlabel(xVars{j}, 'FontSize', 10);
        end
        if j == 1              % first column → y labels
            ylabel(yVars{i}, 'FontSize', 10);
        end
    end
end

%%
% Reorder T_Conc by datetime
T_Conc = sortrows(T_Conc, 'MatchDateTime');

% Extract variables
time = T_Conc.MatchDateTime;
chloride = T_Conc.Chloride;
nitrate = T_Conc.Nitrate;
sulfate = T_Conc.Sulfate;

% Create figure
figure('Position',[25 25 1200 800])

subplot(2,1,1)
hold on;

% Plot each variable with specified colors
plot(time, sulfate, 'Color', [1, 1, 0], 'LineWidth', 1.5);      % yellow
plot(time, chloride, 'Color', [1, 0.5, 0], 'LineWidth', 1.5);   % orange
plot(time, nitrate, 'Color', [0, 0.45, 0.74], 'LineWidth', 1.5);% blue

% Labels and legend
%xlabel('Date');
ylabel('Mass Concentration (\mug/m^3)','fontsize',12);
legend({'Sulfate', 'Ammonium', 'Nitrate'}, 'Location', 'best','box','off','fontsize',16);
grid on;
box on;
xticklabels('')

subplot(2,1,2)
hold on;

% Plot each variable with specified colors
plot(time, T_Conc.MSA,   'r-',  'LineWidth', 1);   % red
plot(time, T_Conc.SVOOA, 'g--', 'LineWidth', 1);   % green with stars
plot(time, T_Conc.LVOOA, 'b-',  'LineWidth', 1);   % blue
plot(time, T_Conc.HOA,   'k-.', 'LineWidth', 1);   % black dash-dot


% Labels and legend
%xlabel('Date');
ylabel('Mass Concentration (\mug/m^3)','fontsize',12);
legend({'MSA','SVOOA','LVOOA','HOA'}, 'Location', 'best','box','off','fontsize',16);
grid on;
box on;

%%
% Calculate NaN-means for each variable
mean_MSA   = nanmean(T_Conc.MSA);
mean_SVOOA = nanmean(T_Conc.SVOOA);
mean_LVOOA = nanmean(T_Conc.LVOOA);
mean_HOA   = nanmean(T_Conc.HOA);

% Display results
fprintf('NaN-means:\n');
fprintf('MSA   = %.4f\n', mean_MSA);
fprintf('SVOOA = %.4f\n', mean_SVOOA);
fprintf('LVOOA = %.4f\n', mean_LVOOA);
fprintf('HOA   = %.4f\n', mean_HOA);
