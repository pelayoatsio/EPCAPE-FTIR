%Author: Christian Pelayo
%Affiliation: Scripps Institution of Oceanography
%Purpose: Compares NR-NV to Soledad NR and NV PMF Factors excluding and
%retaining a fire event
%Makes Figure S6, S7, and S8
%Date Last Edited: 11/05/25

% Clear workspace
clear
clc
close all

% Read in FTIR and auxiliary data
cd 'D:\EPCAPE Correlations'
T_Conc = readtable('FTIRLibraryReuploadConc072924 - UCSDLibraryUploadBDL=0KeepUnidAlc1AcidSTDRep073024.csv');
T_Conc = readtable('REALUCSDLibraryFTIRv102125 - -30highlow.csv');
TTraj = readtable('EPCAPE_trajectory_cluster_UTC_updated.csv');
T_APS = readtable('CombinedAPSData.csv');
T_CPC_Ozone = readtable('Minute_Mean_CPC_Ozone_021725.csv');

load('SP2rBCAppended072224.mat')
T_PMF = readtable('PMF (to send) - PMF_Results.csv');

vars = {'MOA', 'MO_OOA', 'MO_ON', 'LO_OOA', 'HOA'};
means = zeros(1, numel(vars));
for i = 1:numel(vars)
    means(i) = nanmean(T_PMF.(vars{i}));
end
means_percent = means / sum(means) * 100;
disp('Nanmean values:')
disp(array2table(means, 'VariableNames', vars))
disp('Nanmean normalized to %:')
disp(array2table(means_percent, 'VariableNames', vars))

% Filter FTIR table
x3OFG       = T_Conc.x3OFG == 1;
noMaintenance = T_Conc.MaintenanceFlag == 0;
filterMask   = T_Conc.FilterMask == 1;
volumeMin       = T_Conc.volume > 3;
combinedCondition = x3OFG & noMaintenance & filterMask & volumeMin;
T_Conc = T_Conc(combinedCondition, :);

% Read in Met data
MetT = readtable('EPCAPEAppendedMeteorology072324.csv');
MetTime = MetT.Time;
MetRH = MetT.Relative_Humidity;
MetTemp = MetT.Air_Temperature;
MetWS = MetT.Wind_Speed_Average;
Traj_Time = TTraj.DatetimeUTC;
Traj = TTraj.ARMTRAJSFC_FT;
APS_Time = T_APS.Datetime;
APS_Temp = T_APS.Temperature;
TrajSegments = cell(length(T_Conc.Rtart), 1);
Ozone_Time = T_CPC_Ozone.Time_1;
Ozone = T_CPC_Ozone.Ozone_Concentration;
CPC_CN = T_CPC_Ozone.CPC_CN;
CPC_Maintenance_Flag = T_CPC_Ozone.CPC_Maintenance_Flag;
CPC_CN(CPC_Maintenance_Flag ~=0) = NaN;

% Determine back-trajectory for each filter
for i = 1:length(T_Conc.Rtart)
    idx = Traj_Time >= T_Conc.Rtart(i) & Traj_Time <= T_Conc.Rtop(i);
    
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

% Read in PMF data and add to table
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
T_Conc.G_Factor_1 = G_Array(:,1).*11.5;
T_Conc.G_Factor_2 = G_Array(:,2).*5.43;
T_Conc.G_Factor_3 = G_Array(:,3).*6.36;
T_Conc.G_Factor_4 = G_Array(:,4).*7.2;

% Add AMS data to table
cd 'D:\EPCAPE Correlations'
load('AMSJunkedRemoved021726.mat')
AMSPMF = readtable('_bboa_ - Sheet1.csv');
AMS_PMF_Time = AMSPMF.Time_UTC_;
AMS_PMF_BBOA = AMSPMF.x_bboa_;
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
for i = 1:numIntervals
    RtartTime = T_Conc.Rtart(i);
    RtopTime = T_Conc.Rtop(i);
    intervalIndices = AMSTime >= RtartTime & AMSTime <= RtopTime;
    relevantValues = AMSOrganicsMeanCVI(intervalIndices);
    AMSChlorideRelevant = AMSAmmoniumMeanCVI(intervalIndices);
    AMSNitrateRelevant = AMSNitrateMeanCVI(intervalIndices);
    Sulfateloop = AMSSulfateMeanCVI(intervalIndices);
    intervalMetIndices = MetTime >= RtartTime & MetTime <= RtopTime;
    RHloop = MetRH(intervalMetIndices);
    Temploop = MetTemp(intervalMetIndices);
    WSloop = MetWS(intervalMetIndices);
    PMF_Interval = T_PMF.Time_UTC_ >= RtartTime & T_PMF.Time_UTC_ <= RtopTime;
    T_MOA_loop = T_PMF.MOA(PMF_Interval);
    T_MO_OOA_loop = T_PMF.MO_OOA(PMF_Interval);
    T_MO_ON_loop = T_PMF.MO_ON(PMF_Interval);
    T_LO_OOA_loop = T_PMF.LO_OOA(PMF_Interval);
    T_HOA_loop = T_PMF.HOA(PMF_Interval);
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
    intervalAPSIndices = APS_Time >= RtartTime & APS_Time <= RtopTime;
    APSTempValues(i) = nanmedian(APS_Temp(intervalAPSIndices));
end
for i = 1:numIntervals
    RtartTime = T_Conc.Rtart(i);
    RtopTime = T_Conc.Rtop(i);
    intervalIndices = AMS_PMF_Time >= RtartTime & AMS_PMF_Time <= RtopTime;
    relevantValues = AMS_PMF_BBOA(intervalIndices);
    nanmedianAMSBBOA(i) = nanmedian(relevantValues);
end

% Add CPC and Ozone data to table
CPCValues = [];
OzoneValues = [];
for i = 1:numIntervals
    RtartTime = T_Conc.Rtart(i);
    RtopTime = T_Conc.Rtop(i);
    intervalIndices = Ozone_Time >= RtartTime & Ozone_Time <= RtopTime;
    relevantValues1 = Ozone(intervalIndices);
    relevantValues2 = CPC_CN(intervalIndices);
    OzoneValues(i) = nanmedian(relevantValues1);
    CPCValues(i) = nanmedian(relevantValues2);
end

% Add SP2 data to table
rBC_datetime = datetime(rBC_time, 'ConvertFrom', 'datenum');
rBCValues = [];
for i = 1:numIntervals
    RtartTime = T_Conc.Rtart(i);
    RtopTime = T_Conc.Rtop(i);
    intervalIndices = rBC_datetime >= RtartTime & rBC_datetime <= RtopTime;
    relevantValues = rBC_mass(intervalIndices);
    rBCValues(i) = nanmedian(relevantValues);
end

T_Conc.nanmedianOrganics = nanmedianValues;
T_Conc.nanmeanOrganics = nanmeanValues;
T_Conc.RHValues = RHValues;
T_Conc.TempValues = TempValues;
T_Conc.APSTempValues = APSTempValues;
T_Conc.WSValues = WSValues;
T_Conc.BBOA = nanmedianAMSBBOA';
T_Conc.CPC = CPCValues';
T_Conc.Ozone = OzoneValues';
T_Conc.rBC = rBCValues';
T_Conc.Chloride = AMSChlorideValues;
T_Conc.Nitrate = AMSNitrateValues;
T_Conc.Sulfate = AMSSulfateValues;
T_Conc.PMFMOA = PMFMOA;
T_Conc.PMFMO_OOA = PMFMO_OOA;
T_Conc.PMFMO_ON = PMFMO_ON;
T_Conc.PMFLO_OOA = PMFLO_OOA;
T_Conc.PMFHOA = PMFHOA;

mean_PMFMOA     = nanmean(T_Conc.PMFMOA);
mean_PMFMO_OOA  = nanmean(T_Conc.PMFMO_OOA);
mean_PMFMO_ON   = nanmean(T_Conc.PMFMO_ON);
mean_PMFLO_OOA  = nanmean(T_Conc.PMFLO_OOA);
mean_PMFHOA     = nanmean(T_Conc.PMFHOA);

fprintf('NaN-means:\n');
fprintf('PMFMOA     = %.4f\n', mean_PMFMOA);
fprintf('PMFMO_OOA  = %.4f\n', mean_PMFMO_OOA);
fprintf('PMFMO_ON   = %.4f\n', mean_PMFMO_ON);
fprintf('PMFLO_OOA  = %.4f\n', mean_PMFLO_OOA);
fprintf('PMFHOA     = %.4f\n', mean_PMFHOA);

mean_Chloride = nanmean(T_Conc.Chloride);
mean_Nitrate  = nanmean(T_Conc.Nitrate);
mean_Sulfate  = nanmean(T_Conc.Sulfate);

fprintf('NaN-means:\n');
fprintf('Chloride = %.4f\n', mean_Chloride);
fprintf('Nitrate  = %.4f\n', mean_Nitrate);
fprintf('Sulfate  = %.4f\n', mean_Sulfate);

% Determine back-trajectory of each filter (duplicate)
cd 'D:\EPCAPE Correlations'
TTraj = readtable('EPCAPE_trajectory_cluster_UTC_updated.csv');
Rtart = T_Conc.Rtart;
Rtop = T_Conc.Rtop;
Traj_Time = TTraj.DatetimeUTC;
Traj = TTraj.ARMTRAJSFC_FT;
TrajSegments = cell(length(Rtart), 1);
for i = 1:length(Rtart)
    idx = Traj_Time >= Rtart(i) & Traj_Time <= Rtop(i);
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

T_Conc.ARMTRAJ58 = ARMTRAJ58;

% Read in XRF data and add to table
cd 'D:\EPCAPE Week 090224\090224'
XRFT = readtable('XRF_data_Idealized_Start.csv');
XRFT.Properties.VariableNames{'DateTimeStartUTC'} = 'MatchDateTime';
T_Conc.Properties.VariableNames{'Start'} = 'MatchDateTime';
T_Conc_XRF = innerjoin(XRFT, T_Conc, 'Keys', 'MatchDateTime');
T_Conc_XRF = T_Conc_XRF(T_Conc_XRF.Location == 1,:);

%% Figure S13
vars = {'PMFMOA', 'PMFMO_OOA', 'PMFMO_ON', 'PMFLO_OOA', 'PMFHOA'};
titles = {'NR MB-OOA', 'NR MO-OOA', 'NR C-OOA', 'NR LO-OOA', 'NR HOA'};

nVars = numel(vars);

figure('Position', [50 50 1400 1200])  % square layout
t = tiledlayout(nVars, nVars, 'TileSpacing', 'compact', 'Padding', 'compact');

for i = 1:nVars
    for j = 1:nVars
        ax = nexttile((i-1)*nVars + j);
        if i == j
            text(0.5, 0.5, titles{i}, ...
                'Units', 'normalized', ...
                'HorizontalAlignment', 'center', ...
                'VerticalAlignment', 'middle', ...
                'FontSize', 14, 'FontWeight', 'bold');
            axis off
        else
            x = T_Conc.(vars{j});
            y = T_Conc.(vars{i});
            idx = x < 0.01 | y < 0.01;
            x(idx) = NaN;
            y(idx) = NaN;
            nanIdx = isnan(x) | isnan(y);
            x = x(~nanIdx);
            y = y(~nanIdx);
            scatter(x, y, 30, 'filled', ...
                'MarkerFaceAlpha', 0.4, ...
                'MarkerEdgeAlpha', 0.2, ...
                'MarkerFaceColor', [0 0 0]);
            hold on; box on; grid on;
            if numel(x) > 2
                p = polyfit(x, y, 1);
                x_fit = linspace(min(x), max(x), 100);
                y_fit = polyval(p, x_fit);
                plot(x_fit, y_fit, '--', 'LineWidth', 1.5, 'Color', [0 0 0]);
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
        if i == 1 && j ~= i
            title(titles{j}, 'FontSize', 12)   % column titles
        end
        if j == 1 && i ~= j
            ylabel(titles{i}, 'FontSize', 12,'fontweight','bold')  % row labels
        end
        if i == nVars-1
            ylim([0 1.8])
        elseif i == nVars
            ylim([0 0.8])
        end
        if i == nVars
            ax.XTickLabelMode = 'auto';
        elseif i == nVars-1 && j == nVars
            ax.XTickLabelMode = 'auto';
        else
            ax.XTickLabel = [];
        end
        if j == 1 || j == 2
            ax.YTickLabelMode = 'auto';
        else
            ax.YTickLabel = [];
        end
    end
end

%% Figure S6
figure('Position', [25 25 1600 800])  % Wider figure for 5 plots
t = tiledlayout(2, 5, 'TileSpacing', 'tight', 'Padding', 'compact');

vars = {'PMFMOA', 'PMFMO_OOA', 'PMFMO_ON', 'PMFLO_OOA', 'PMFHOA'};

for i = 1:5
    nexttile(i)
    x = T_Conc.(vars{i});
    y = T_Conc.nanmedianOrganics - T_Conc.OMsum;
    idx = x < 0.01;
    x(idx) = NaN;
    y(idx) = NaN;
    nanIdx = isnan(x) | isnan(y);
    x = x(~nanIdx);
    y = y(~nanIdx);
    scatter(x, y, 60, 'filled', ...
        'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.3, ...
        'MarkerFaceColor', [0 0 0]);
    hold on; box on; grid on;
    p = polyfit(x, y, 1);
    x_fit = linspace(min(x), max(x), 100);
    y_fit = polyval(p, x_fit);
    plot(x_fit, y_fit, '--', 'LineWidth', 2, 'Color', [0 0 0]);
    [R, P] = corrcoef(x, y);
    text(0.05, 0.95, ...
        sprintf('R = %.2f\np = %.2f\nn = %d', ...
        R(1,2), P(1,2), length(x)), ...
        'Units', 'normalized', ...
        'FontSize', 14, ...
        'Color', [0 0 0], ...
        'HorizontalAlignment', 'left', ...
        'VerticalAlignment', 'top');
    ylim([0 6]);
    xlabel('Mass Concentration (µg/m^3)', 'FontSize', 14)
    if i == 1
        ylabel('NR Organics - NV OM (µg/m^3)', 'FontSize', 14);
        xlim([0 0.5])
    else
        ylabel('')
    end
    if i == 2
        xlim([0 3])
    end
    if i == 4
        xlim([0 2])
    end
    if i == 5
        xlim([0 0.7])
    end
end
titles = {'NR S-OOA', 'NR MO-OOA', 'NR C-OOA', 'NR LO-OOA', 'NR HOA'};
for i = 1:5
    ax = nexttile(i);  
    text(ax.XLim(2), ax.YLim(2), titles{i}, ...
        'FontSize', 16, 'FontWeight', 'bold', ...
        'VerticalAlignment', 'top', 'HorizontalAlignment', 'right');
end
for i = 2:5
    nexttile(i)
    yticklabels('')
end
for i = 1:5
    nexttile(i)
    xticklabels('')
end

RtartDate = datetime(2023,9,21);
endDate   = datetime(2023,9,28);
mask = T_Conc.MatchDateTime < RtartDate | T_Conc.MatchDateTime > endDate;
T_Conc = T_Conc(mask,:);

vars = {'PMFMOA', 'PMFMO_OOA', 'PMFMO_ON', 'PMFLO_OOA', 'PMFHOA'};

for i = 1:5
    nexttile(i+5)
    x = T_Conc.(vars{i});
    y = T_Conc.nanmedianOrganics - T_Conc.OMsum;
    idx = x < 0.01;
    x(idx) = NaN;
    y(idx) = NaN;
    nanIdx = isnan(x) | isnan(y);
    x = x(~nanIdx);
    y = y(~nanIdx);
    scatter(x, y, 60, 'filled', ...
        'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.3, ...
        'MarkerFaceColor', [0 0 0]);
    hold on; box on; grid on;
    p = polyfit(x, y, 1);
    x_fit = linspace(min(x), max(x), 100);
    y_fit = polyval(p, x_fit);
    plot(x_fit, y_fit, '--', 'LineWidth', 2, 'Color', [0 0 0]);
    [R, P] = corrcoef(x, y);
    text(0.05, 0.95, ...
        sprintf('R = %.2f\np = %.2f\nn = %d', ...
        R(1,2), P(1,2), length(x)), ...
        'Units', 'normalized', ...
        'FontSize', 14, ...
        'Color', [0 0 0], ...
        'HorizontalAlignment', 'left', ...
        'VerticalAlignment', 'top');
    ylim([0 6]);
    xlabel('Mass Concentration (µg/m^3)', 'FontSize', 14)
    if i == 1
        ylabel('NR Organics - NV OM (µg/m^3)', 'FontSize', 14);
        xlim([0 0.5])
    else
        ylabel('')
    end
    if i == 2
        xlim([0 3])
    end
    if i == 4
        xlim([0 2])
    end
    if i == 5
        xlim([0 0.7])
    end
end
titles = {'NR S-OOA', 'NR MO-OOA', 'NR C-OOA', 'NR LO-OOA', 'NR HOA'};
for i = 1:5
    ax = nexttile(i);  % get handle to current tile
    text(ax.XLim(2), ax.YLim(2), titles{i}, ...
        'FontSize', 16, 'FontWeight', 'bold', ...
        'VerticalAlignment', 'top', 'HorizontalAlignment', 'right');
end
titles = {'NR S-OOA', 'NR MO-OOA', 'NR C-OOA', 'NR LO-OOA', 'NR HOA'};
for i = 1:5
    ax = nexttile(i+5);  % get handle to current tile
    text(ax.XLim(2), ax.YLim(2), titles{i}, ...
        'FontSize', 16, 'FontWeight', 'bold', ...
        'VerticalAlignment', 'top', 'HorizontalAlignment', 'right');
end
for i = 2:5
    nexttile(i)
    yticklabels('')
end
for i = 7:10
    nexttile(i)
    yticklabels('')
end
for i = 1:5
    nexttile(i)
    xticklabels('')
    xlabel('')
end
for i = 6:7
    nexttile(i)
    xlabel('')
end
for i = 9:10
    nexttile(i)
    xlabel('')
end
nexttile(6)
text(0.05, 0.95, 'b) Excluding Sept 21 - 28', ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'top', ...
    'FontSize', 12, ...
    'FontWeight', 'bold');
nexttile(1)
text(0.05, 0.95, 'a) Retaining Sept 21 - 28', ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'top', ...
    'FontSize', 12, ...
    'FontWeight', 'bold');
letters = 'a':'h';  % generate letters a–h
for n = 1:8
    nexttile(n)
    text(0.05, 0.95, sprintf('%s)', letters(n)), ...
        'Units', 'normalized', ...
        'FontWeight', 'bold', ...
        'FontSize', 12, ...
        'HorizontalAlignment', 'left', ...
        'VerticalAlignment', 'top');
end

%% Figure S8
fig = figure;
t = tiledlayout(5,4);
t.TileSpacing = 'compact';
t.Padding = 'compact';

pmf_vars = {'PMFMOA', 'PMFMO_OOA', 'PMFMO_ON', 'PMFLO_OOA', 'PMFHOA'};
pmf_vars_new = {'PMFS-OOA','PMFMO-OOA','PMFC-OOA','PMFLO-OOA','PMFHOA'};

for k = 1:length(pmf_vars)
    newName = pmf_vars_new{k};
    T_Conc.Properties.VariableNames{pmf_vars{k}} = newName;
end

fig = figure('Position',[25 25 1000 1600]);
t = tiledlayout(5, 4);
t.TileSpacing = 'compact';
t.Padding = 'compact';

RtartDate = datetime(2023, 9, 20);
endDate = datetime(2023, 9, 28);

idxRemove = T_Conc.MatchDateTime >= RtartDate & T_Conc.MatchDateTime <= endDate;

pmf_vars = {'PMFS-OOA','PMFMO-OOA','PMFC-OOA','PMFLO-OOA','PMFHOA'};
x = T_Conc.G_Factor_1;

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
    p = polyfit(x_valid, y_valid, 1);
    x_fit = linspace(min(x_valid), max(x_valid), 100);
    y_fit = polyval(p, x_fit);
    plot(x_fit, y_fit, '--', 'LineWidth', 2, 'Color', [0.2 0.2 0.7]);
    [R, P] = corrcoef(x_valid, y_valid);
    label_str = strrep(erase(pmf_vars{i}, 'PMF'), '_', ' ');   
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

x = T_Conc.G_Factor_2;
for i = 1:length(pmf_vars)
    tileIdx = (i - 1) * 4 + 2;  
    nexttile(tileIdx);
    y = T_Conc.(pmf_vars{i});
    valid = x > 0.01 & y > 0.01;
    x_valid = x(valid);
    y_valid = y(valid);
    scatter(x_valid, y_valid, 60, 'filled', ...
        'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.3, ...
        'MarkerFaceColor', [0 0.5 1]);
    hold on; box on; grid on;
    p = polyfit(x_valid, y_valid, 1);
    x_fit = linspace(min(x_valid), max(x_valid), 100);
    y_fit = polyval(p, x_fit);
    plot(x_fit, y_fit, '--', 'LineWidth', 2, 'Color', [0 0.5 1]);
    [R, P] = corrcoef(x_valid, y_valid);
    label_str = strrep(erase(pmf_vars{i}, 'PMF'), '_', ' ');   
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

x = T_Conc.G_Factor_3;
for i = 1:length(pmf_vars)
    tileIdx = (i - 1) * 4 + 3;  
    nexttile(tileIdx);
    y = T_Conc.(pmf_vars{i});
    valid = x > 0.01 & y > 0.01;
    x_valid = x(valid);
    y_valid = y(valid);
    scatter(x_valid, y_valid, 60, 'filled', ...
        'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.3, ...
        'MarkerFaceColor', [1, 0.08, 0.58]);
    hold on; box on; grid on;
    p = polyfit(x_valid, y_valid, 1);
    x_fit = linspace(min(x_valid), max(x_valid), 100);
    y_fit = polyval(p, x_fit);
    plot(x_fit, y_fit, '--', 'LineWidth', 2, 'Color', [1, 0.08, 0.58]);
    [R, P] = corrcoef(x_valid, y_valid);
    label_str = strrep(erase(pmf_vars{i}, 'PMF'), '_', ' ');   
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

x = T_Conc.G_Factor_4;
for i = 1:length(pmf_vars)
    tileIdx = (i - 1) * 4 + 4;  
    nexttile(tileIdx);
    y = T_Conc.(pmf_vars{i});
    valid = x > 0.01 & y > 0.01;
    x_valid = x(valid);
    y_valid = y(valid);
    scatter(x_valid, y_valid, 60, 'filled', ...
        'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.3, ...
        'MarkerFaceColor', [0.5, 0, 0.13]);
    hold on; box on; grid on;
    p = polyfit(x_valid, y_valid, 1);
    x_fit = linspace(min(x_valid), max(x_valid), 100);
    y_fit = polyval(p, x_fit);
    plot(x_fit, y_fit, '--', 'LineWidth', 2, 'Color', [0.5, 0, 0.13]);
    [R, P] = corrcoef(x_valid, y_valid);
    label_str = strrep(erase(pmf_vars{i}, 'PMF'), '_', ' ');   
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

ytileIdx = [2, 3, 4, 6, 7, 8, 10, 11, 12, 14, 15, 16, 18, 19, 20];
for k = ytileIdx
    ax = nexttile(k);
    ax.YTickLabels = [];
end
xtileIdx = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16];
for k = xtileIdx
    ax = nexttile(k);
    ax.XTickLabels = [];
end

nexttile(1)
ylabel('S-OOA','fontsize',14)
nexttile(5)
ylabel('MO-OOA','fontsize',14)
nexttile(13)
ylabel('LO-OOA','fontsize',14)
nexttile(17)
ylabel('HOA','fontsize',14)

%% Figure S7
figure('Position',[25 25 1800 600])
t = tiledlayout(2, 4, 'TileSpacing', 'tight', 'Padding', 'compact');

customColors = [0, 0, 0.5;      
                    0, 0.75, 1;      
                1, 0.08, 0.58;
                0.5, 0, 0.13];  
plotOrder = [1, 2, 3, 4];

for i = 1:4
    nexttile(i)
    factorIdx = plotOrder(i);
    x = T_Conc.(sprintf('G_Factor_%d', factorIdx));
    y = T_Conc.nanmedianOrganics - T_Conc.OMsum;
    idx = x < 0.01;
    x(idx) = NaN;
    y(idx) = NaN;
    nanIdx = isnan(x) | isnan(y);
    x = x(~nanIdx);
    y = y(~nanIdx);
    scatter(x, y, 60, 'filled', ...
        'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.3, ...
        'MarkerFaceColor', customColors(factorIdx, :));
    hold on; box on; grid on;
    p = polyfit(x, y, 1);
    x_fit = linspace(min(x), max(x), 100);
    y_fit = polyval(p, x_fit);
    if i == 2 | i == 4
    plot(x_fit, y_fit, '--', 'LineWidth', 2, 'Color', customColors(factorIdx, :));
    end
    [R, P] = corrcoef(x, y);
text(0.95, 0.95, ...
    sprintf('R = %.2f\np = %.2f\nn = %d', ...
    R(1,2), P(1,2), length(x)), ...
    'Units', 'normalized', ...
    'FontSize', 14, ...
    'Color', [0 0 0], ...
    'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'top');
    xlim([0 2]); ylim([0 6]);
    xlabel('Mass Concentration (µg/m^3)                                                 ', 'FontSize', 16)
    if i == 1
        ylabel('NR Organics - NV OM (µg/m^3)','fontsize',16);
    else
        ylabel('')
    end
end

nexttile(1)
nexttile(2)
yticklabels('')
hold on
nexttile(3)
yticklabels('')
p1 = plot(NaN,NaN,'-','Color',[0, 0, 0.5],'LineWidth',2);      % FF1
p2 = plot(NaN,NaN,'-','Color',[0, 0.75, 1],'LineWidth',2);     % FF2
p3 = plot(NaN,NaN,'-','Color',[1, 0.08, 0.58],'LineWidth',2);  % Dust-Correlated
p4 = plot(NaN,NaN,'-','Color',[0.5, 0, 0.13],'LineWidth',2);   % BB
legend([p1 p2 p3 p4], {'SC','FF','DC','BB'}, ...
    'Location','northwest','FontSize',12,'Box','off');
nexttile(4)
yticklabels('')
nexttile(1)
xticklabels('')
nexttile(2)
xticklabels('')
nexttile(3)
xticklabels('')
nexttile(4)
xticklabels('')
nexttile(1)
text(0.05, 0.95, 'a) Including Sept 21 - 28', ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'top', ...
    'FontSize', 12, ...
    'FontWeight', 'bold');

RtartDate = datetime(2023,9,21);
endDate   = datetime(2023,9,28);
mask = T_Conc.MatchDateTime < RtartDate | T_Conc.MatchDateTime > endDate;
T_Conc = T_Conc(mask,:);

plotOrder = [1, 2, 3, 4];

for i = 1:4
    nexttile(i+4)
    factorIdx = plotOrder(i);
    x = T_Conc.(sprintf('G_Factor_%d', factorIdx));
    y = T_Conc.nanmedianOrganics - T_Conc.OMsum;
    idx = x < 0.01;
    x(idx) = NaN;
    y(idx) = NaN;
    nanIdx = isnan(x) | isnan(y);
    x = x(~nanIdx);
    y = y(~nanIdx);
    scatter(x, y, 60, 'filled', ...
        'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.3, ...
        'MarkerFaceColor', customColors(factorIdx, :));
    hold on; box on; grid on;
    p = polyfit(x, y, 1);
    x_fit = linspace(min(x), max(x), 100);
    y_fit = polyval(p, x_fit);
    if i == 2 | i == 4
    plot(x_fit, y_fit, '--', 'LineWidth', 2, 'Color', customColors(factorIdx, :));
    end
    [R, P] = corrcoef(x, y);
text(0.95, 0.95, ...
    sprintf('R = %.2f\np = %.2f\nn = %d', ...
    R(1,2), P(1,2), length(x)), ...
    'Units', 'normalized', ...
    'FontSize', 14, ...
    'Color', [0 0 0], ...
    'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'top');
    xlim([0 2]); ylim([0 6]);
    xlabel('Mass Concentration (µg/m^3)                                                 ', 'FontSize', 16)
    if i == 1
        ylabel('NR Organics - NV OM (µg/m^3)','fontsize',16);
    else
        ylabel('')
    end
end

nexttile(1)
nexttile(2)
yticklabels('')
hold on
nexttile(6)
yticklabels('')
nexttile(7)
yticklabels('')
xlabel('')
nexttile(8)
yticklabels('')
xlabel('')
nexttile(3)
yticklabels('')
xlabel('')
p1 = plot(NaN,NaN,'-','Color',[0, 0, 0.5],'LineWidth',2);     
p2 = plot(NaN,NaN,'-','Color',[0, 0.75, 1],'LineWidth',2);     
p3 = plot(NaN,NaN,'-','Color',[1, 0.08, 0.58],'LineWidth',2);  
p4 = plot(NaN,NaN,'-','Color',[0.5, 0, 0.13],'LineWidth',2);   
legend([p1 p2 p3 p4], {'SC','FF','DC','BB'}, ...
    'Location','north','FontSize',12,'Box','off');

nexttile(4)
yticklabels('')
nexttile(1)
xticklabels('')
xlabel('')
nexttile(2)
xticklabels('')
xlabel('')
nexttile(3)
xticklabels('')
xlabel('')
nexttile(4)
xticklabels('')
xlabel('')
nexttile(5)
text(0.05, 0.95, 'b) Excluding Sept 21 - 28', ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'top', ...
    'FontSize', 12, ...
    'FontWeight', 'bold');
xlabel('')

letters = 'a':'t'; 

for i = 1:8
    ax = nexttile(i);
    
    
    text(0.05, 0.95, [letters(i) ')'], ...
        'FontWeight', 'bold', 'FontSize', 12, ...
        'Units', 'normalized', ...
        'VerticalAlignment', 'top', 'HorizontalAlignment', 'left');
end