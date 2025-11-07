%Author: Christian Pelayo
%Affiliation: Scripps Institution of Oceanography
%Purpose: Calculates NV Ammonium and compares NV Ammonium to NR Sulfate and
%NR Ammonium to NR Nitrate
%Makes Figure S9
%Date Last Edited: 11/05/25

% Clear workspace
clear
clc
close all

customColors = [255/255 0 255/255; 0 0 255/255; 255/255 128/255 0; 0 1 0; 0 128/255 128/255];

% Read in PMF data
cd 'C:\PMF\090825PM1Sol'
wavenumber = table2array(readtable('variables.TXT'));
cd 'C:\PMF\100625SolAmmSub30\soln_094'
G_Table = readtable('G_FACTOR.TXT');
F_Table = readtable('F_FACTOR.TXT');
G_Array = table2array(G_Table);
F_Array = table2array(F_Table);

% Join FTIR and PMF
cd 'D:\EPCAPE Correlations'
Conc_T = readtable('FTIRLibraryReuploadConc072924 - UCSDLibraryUploadBDL=0KeepUnidAlc1AcidSTDRep073024.csv');
cd 'C:\PMF\100625SolAmmSub30'
fid = fopen('samples.txt', 'r');
samplenames = textscan(fid, '%s', 'Delimiter', '\n');
samplenames = samplenames{1};
[isMatch, idx] = ismember(samplenames, Conc_T.FilterID);

Conc_T_Rearrange = Conc_T(idx(isMatch), :);
Conc_T_Rearrange.G_Factor_1 = G_Array(:,1).*11.5;
Conc_T_Rearrange.G_Factor_2 = G_Array(:,2).*5.43;
Conc_T_Rearrange.G_Factor_3 = G_Array(:,3).*6.36;
Conc_T_Rearrange.G_Factor_4 = G_Array(:,4).*5.2; 

% Join FTIR+PMF and XRF
cd 'D:\EPCAPE Correlations'
XRFT = readtable('XRF_data_Idealized_Start.csv');
XRFT.Properties.VariableNames{'DateTimeStartUTC'} = 'MatchDateTime';
Conc_T_Rearrange.Properties.VariableNames{'Start'} = 'MatchDateTime';
JoinedTable = innerjoin(XRFT, Conc_T_Rearrange, 'Keys', 'MatchDateTime');
JoinedTableXRFConcTSoledad = JoinedTable(JoinedTable.Location == 1|JoinedTable.Location == 0,:);

% Join FTIR+PMF and SP2
cd 'D:\EPCAPE Correlations'
load('SP2rBCAppended072224.mat')
rBC_time_dt = datetime(rBC_time, 'ConvertFrom', 'datenum');
rBC_mass(rBC_mass>1000) = NaN;
median_rBC_mass = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
for i = 1:length(Conc_T_Rearrange.MatchDateTime)
    in_interval = rBC_time_dt >= Conc_T_Rearrange.MatchDateTime(i) & rBC_time_dt <= Conc_T_Rearrange.Stop(i);
    median_rBC_mass(i) = nanmedian(rBC_mass(in_interval));
end

% Join FTIR+PMF and AMS
load('AMSJunkedRemoved091724.mat');
mean_ammonium = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
mean_chloride = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
mean_nitrate = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
mean_organics = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
mean_sulfate = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
for i = 1:length(Conc_T_Rearrange.MatchDateTime)
    in_interval = AMSTime >= Conc_T_Rearrange.MatchDateTime(i) & AMSTime <= Conc_T_Rearrange.Stop(i);
    mean_ammonium(i) = nanmean(AMSAmmoniumMeanCVI(in_interval));
    mean_chloride(i) = nanmean(AMSChlorideMeanCVI(in_interval));
    mean_nitrate(i) = nanmean(AMSNitrateMeanCVI(in_interval));
    mean_organics(i) = nanmean(AMSOrganicsMeanCVI(in_interval));
    mean_sulfate(i) = nanmean(AMSSulfateMeanCVI(in_interval));
end

% Join FTIR+PMF and Met
MetT = readtable('EPCAPEAppendedMeteorology072324.csv');
Met_Time = MetT.Time;
Wind_Speed = MetT.Wind_Speed_Average;
Air_Temp = MetT.Air_Temperature;
RH = MetT.Relative_Humidity;
mean_Wind_Speed = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
mean_Air_Temp = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
mean_RH = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
for i = 1:length(Conc_T_Rearrange.MatchDateTime)
    in_interval = Met_Time >= Conc_T_Rearrange.MatchDateTime(i) & Met_Time <= Conc_T_Rearrange.Stop(i);
    mean_Wind_Speed(i) = nanmean(Wind_Speed(in_interval));
    mean_Air_Temp(i) = nanmean(Air_Temp(in_interval));
    mean_RH(i) = nanmean(RH(in_interval));
end

% Join FTIR+PMF and Radiation
cd 'D:\EPCAPE Correlations'

load('EPCSKYRAD100824.mat')
mean_shortdn = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
skyrad_time = datetime(skyrad_time, 'TimeZone', '');
for i = 1:length(Conc_T_Rearrange.MatchDateTime)
    in_interval = skyrad_time >= Conc_T_Rearrange.MatchDateTime(i) & skyrad_time <= Conc_T_Rearrange.Stop(i);
    mean_shortdn(i) = nanmean(dnshort(in_interval));

end

% Join FTIR+PMF and ARMTRAJ
cd 'D:\EPCAPE Correlations'
TTraj = readtable('EPCAPE_trajectory_cluster_UTC_updated.csv');
Start = Conc_T_Rearrange.MatchDateTime;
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

Conc_T1 = Conc_T_Rearrange(ARMTRAJ58 == 1, :);
Conc_T2 = Conc_T_Rearrange(ARMTRAJ58 == 2, :);
Conc_T3 = Conc_T_Rearrange(ARMTRAJ58 == 3, :);
Conc_T4 = Conc_T_Rearrange(ARMTRAJ58 == 4, :);
Conc_T5 = Conc_T_Rearrange(ARMTRAJ58 == 5, :);

% Add NV Ammonium to table
cd 'D:\EPCAPE071124\FTIR R Software\EPCAPE FTIR Campaign\outputs0100625PM1SolAmmSub40'
AmmTable = readtable('peakareas-30.csv')

Conc_T_Rearrange.AmmAbs = AmmTable.ammScaling;
X = [mean_ammonium, mean_chloride, mean_nitrate, mean_organics, mean_sulfate];
xNames = {'Ammonium', 'Chloride', 'Nitrate', 'Organics', 'Sulfate'};
y = Conc_T_Rearrange.AmmAbs;
figure('Position',[100 100 2000 400]); 

for i = 1:5
    subplot(1,5,i)
    xi = X(:, i);
    valid = xi > 0 & y > 0;
    xi = xi(valid);
    yi = y(valid);
    scatter(xi, yi, 50, 'b', 'filled'); hold on
    p = polyfit(xi, yi, 1);  
    yfit = polyval(p, xi);
    plot(xi, yfit, 'r', 'LineWidth', 2)
    [r, pval] = corr(xi, yi, 'Rows', 'complete');
    text(0.05, 0.95, sprintf('r=%.2f\nm=%.2f\np=%.3f', r, p(1), pval), ...
        'Units', 'normalized', 'VerticalAlignment','top', 'FontSize',10)
    xlabel([xNames{i} ' Mass Concentration (ug/m^3)'])
    ylabel('Ammonium Absorbance')
    grid on
    box on
end
sgtitle('AMS NR Species vs FTIR Ammonium Absorbance', 'FontSize', 14)

cd 'D:\EPCAPE071124\FTIR R Software\EPCAPE FTIR Campaign\outputs0100625PM1SolAmmSub40'
AmmTable = readtable('peakareas-30.csv')
Conc_T_Rearrange.AmmAbs = AmmTable.ammScaling.*Conc_T_Rearrange.volume./13.8;
X = [mean_ammonium, mean_chloride, mean_nitrate, mean_organics, mean_sulfate];
xNames = {'Ammonium', 'Chloride', 'Nitrate', 'Organics', 'Sulfate'};
y = Conc_T_Rearrange.AmmAbs;

figure('Position',[100 100 2000 400]);  
for i = 1:5
    subplot(1,5,i)
    xi = X(:, i);
    valid = xi > 0 & y > 0;
    xi = xi(valid);
    yi = y(valid);
    scatter(xi, yi, 50, 'b', 'filled'); hold on
    p = polyfit(xi, yi, 1); 
    yfit = polyval(p, xi);
    plot(xi, yfit, 'r', 'LineWidth', 2)
    [r, pval] = corr(xi, yi, 'Rows', 'complete');
    text(0.05, 0.95, sprintf('r=%.2f\nm=%.2f\np=%.3f', r, p(1), pval), ...
        'Units', 'normalized', 'VerticalAlignment','top', 'FontSize',10)
    xlabel([xNames{i} ' Mass Concentration (ug/m^3)'])
    ylabel('Ammonium Absorbance')
    grid on
    box on
end

sgtitle('Normalized To Filter Volume AMS NR Species vs FTIR Ammonium Absorbance', 'FontSize', 14)

Conc_T_Rearrange_Sol = Conc_T_Rearrange;
Conc_T_Rearrange_Sol.Amm = mean_ammonium;
Conc_T_Rearrange_Sol.Sulf = mean_sulfate;
Conc_T_Rearrange_Sol = sortrows(Conc_T_Rearrange_Sol, 'MatchDateTime');

figure(20)
subplot(2,1,1)
hold on
plot(Conc_T_Rearrange_Sol.MatchDateTime',Conc_T_Rearrange_Sol.AmmAbs*6./Conc_T_Rearrange.volume);
plot(Conc_T_Rearrange_Sol.MatchDateTime',Conc_T_Rearrange_Sol.Amm);
legend('Ammonium Absorbance','NR Ammonium','box','off')
box on
grid on
title('Mt. Soledad','fontsize',16)

subplot(2,1,2)
hold on
plot(Conc_T_Rearrange_Sol.MatchDateTime',Conc_T_Rearrange_Sol.AmmAbs*6./Conc_T_Rearrange.volume);
plot(Conc_T_Rearrange_Sol.MatchDateTime',Conc_T_Rearrange_Sol.Amm);
legend('Ammonium Absorbance','NR Ammonium','box','off')
box on
grid on
title('Scripps Pier','fontsize',16)

x = Conc_T_Rearrange_Sol.Sulf;
y = Conc_T_Rearrange_Sol.AmmAbs;
validIdx = ~isnan(x) & ~isnan(y);
x = x(validIdx);
y = y(validIdx);

%% Figure S9
figure(25)
tiledlayout(1,2,'TileSpacing','tight','Padding','tight');

nexttile(1)
scatter(x, y, 50, 'MarkerFaceColor', [1 0 0], 'MarkerEdgeColor', 'none', ...
    'MarkerFaceAlpha', 0.3); 
hold on;
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, 'r', 'LineWidth', 2); 
[R, P] = corrcoef(x, y);
r_value = R(1,2);
p_value = P(1,2);
text(0.05, 0.95, ...
    {'Mt. Soledad', sprintf('R = %.2f, p = %.2f', r_value, p_value)}, ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'top', ...
    'Color', 'r', ...
    'FontSize', 12);
xlabel('Sulfate');
ylabel('Ammonium Abs');
box on;
grid on;

x = mean_nitrate;
y = mean_ammonium;
mask = ~isnan(x) & ~isnan(y);  % keep only elements where both are not NaN
x = x(mask);
y = y(mask);

nexttile(2)
scatter(x, y, 50, 'MarkerFaceColor', [1 0 0], 'MarkerEdgeColor', 'none', ...
    'MarkerFaceAlpha', 0.3); 
hold on;
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, 'r', 'LineWidth', 2);
[R, P] = corrcoef(x, y);
r_value = R(1,2);
p_value = P(1,2);
text(0.05, 0.95, ...
    {'Mt. Soledad', sprintf('r = %.2f, p = %.2f', r_value, p_value)}, ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'top', ...
    'Color', 'r', ...
    'FontSize', 12);
xlabel('Sulfate');
ylabel('Ammonium Abs');
box on;
grid on;

clear
clc
customColors = [255/255 0 255/255; 0 0 255/255; 255/255 128/255 0; 0 1 0; 0 128/255 128/255];

% Repeat setup code for Pier
cd 'C:\PMF\100625PierAmmsub30v2'
wavenumber = table2array(readtable('variables.TXT'));

%%
%Getting factors
cd 'C:\PMF\100625PierAmmsub30v2\soln_094'
G_Table = readtable('G_FACTOR.TXT');
F_Table = readtable('F_FACTOR.TXT');
G_Array = table2array(G_Table);
F_Array = table2array(F_Table);

cd 'D:\EPCAPE Correlations'
Conc_T = readtable('FTIRLibraryReuploadConc072924 - UCSDLibraryUploadBDL=0KeepUnidAlc1AcidSTDRep073024.csv');

cd 'C:\PMF\100625PierAmmsub30v2'
fid = fopen('samples.txt', 'r');
samplenames = textscan(fid, '%s', 'Delimiter', '\n');
samplenames = samplenames{1};
[isMatch, idx] = ismember(samplenames, Conc_T.FilterID);
Conc_T_Rearrange = Conc_T(idx(isMatch), :);
Conc_T_Rearrange.G_Factor_1 = G_Array(:,1).*11.5;
Conc_T_Rearrange.G_Factor_2 = G_Array(:,2).*5.43;
Conc_T_Rearrange.G_Factor_3 = G_Array(:,3).*6.36;
Conc_T_Rearrange.G_Factor_4 = G_Array(:,4).*5.2;

cd 'D:\EPCAPE Correlations'
XRFT = readtable('XRF_data_Idealized_Start.csv');
XRFT.Properties.VariableNames{'DateTimeStartUTC'} = 'MatchDateTime';
Conc_T_Rearrange.Properties.VariableNames{'Start'} = 'MatchDateTime';

JoinedTable = innerjoin(XRFT, Conc_T_Rearrange, 'Keys', 'MatchDateTime');
JoinedTableXRFConcTSoledad = JoinedTable(JoinedTable.Location == 1|JoinedTable.Location == 0,:);

rowSums = sum(G_Array, 2);
G_Factor_normalized = G_Array ./ rowSums * 100;

G_Factor_sorted2(:, 1) = G_Array(:, 1).*9.92;
G_Factor_sorted2(:, 2) = G_Array(:, 3).*5.25;
G_Factor_sorted2(:, 3) = G_Array(:, 2).*6.33;
G_Factor_sorted2(:, 4) = G_Array(:, 4).*5.25;

Date = Conc_T_Rearrange.MatchDateTime;

G_Factor_mean = nanmean(G_Factor_sorted2);
PM1G_Factor_Mean = G_Factor_mean;

cd 'D:\EPCAPE Correlations'
load('SP2rBCAppended072224.mat')

rBC_time_dt = datetime(rBC_time, 'ConvertFrom', 'datenum');
rBC_mass(rBC_mass>1000) = NaN;
median_rBC_mass = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);

for i = 1:length(Conc_T_Rearrange.MatchDateTime)
    in_interval = rBC_time_dt >= Conc_T_Rearrange.MatchDateTime(i) & rBC_time_dt <= Conc_T_Rearrange.Stop(i);
    median_rBC_mass(i) = nanmedian(rBC_mass(in_interval));
end

load('ACSMJunkRemovedAmmoniumFixed10225.mat')
ACSMNitrateJunkRemoved(isoutlier(ACSMNitrateJunkRemoved)) = NaN;
ACSMAmmoniumJunkRemoved2(isoutlier(ACSMAmmoniumJunkRemoved2)) = NaN;
mean_ammonium = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
mean_chloride = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
mean_nitrate = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
mean_organics = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
mean_sulfate = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
for i = 1:length(Conc_T_Rearrange.MatchDateTime)
    in_interval = ACSMTime >= Conc_T_Rearrange.MatchDateTime(i) & ACSMTime <= Conc_T_Rearrange.Stop(i);
    mean_ammonium(i) = nanmean(ACSMAmmoniumJunkRemoved2(in_interval));
    mean_chloride(i) = nanmean(ACSMChlorideJunkRemoved(in_interval));
    mean_nitrate(i) = nanmean(ACSMNitrateJunkRemoved(in_interval));
    mean_organics(i) = nanmean(ACSMOrganicsJunkRemoved(in_interval));
    mean_sulfate(i) = nanmean(ACSMSulfateJunkRemoved(in_interval));
end

MetT = readtable('EPCAPEAppendedMeteorology072324.csv');
Met_Time = MetT.Time;
Wind_Speed = MetT.Wind_Speed_Average;
Air_Temp = MetT.Air_Temperature;
RH = MetT.Relative_Humidity;
mean_Wind_Speed = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
mean_Air_Temp = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
mean_RH = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
for i = 1:length(Conc_T_Rearrange.MatchDateTime)
    in_interval = Met_Time >= Conc_T_Rearrange.MatchDateTime(i) & Met_Time <= Conc_T_Rearrange.Stop(i);
    mean_Wind_Speed(i) = nanmean(Wind_Speed(in_interval));
    mean_Air_Temp(i) = nanmean(Air_Temp(in_interval));
    mean_RH(i) = nanmean(RH(in_interval));
end

cd 'D:\EPCAPE Correlations'
load('EPCSKYRAD100824.mat')
mean_shortdn = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
skyrad_time = datetime(skyrad_time, 'TimeZone', '');
for i = 1:length(Conc_T_Rearrange.MatchDateTime)
    in_interval = skyrad_time >= Conc_T_Rearrange.MatchDateTime(i) & skyrad_time <= Conc_T_Rearrange.Stop(i);
    mean_shortdn(i) = nanmean(dnshort(in_interval));

end

cd 'D:\EPCAPE Correlations'
TTraj = readtable('EPCAPE_trajectory_cluster_UTC_updated.csv');
Start = Conc_T_Rearrange.MatchDateTime;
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

Conc_T1 = Conc_T_Rearrange(ARMTRAJ58 == 1, :);
Conc_T2 = Conc_T_Rearrange(ARMTRAJ58 == 2, :);
Conc_T3 = Conc_T_Rearrange(ARMTRAJ58 == 3, :);
Conc_T4 = Conc_T_Rearrange(ARMTRAJ58 == 4, :);
Conc_T5 = Conc_T_Rearrange(ARMTRAJ58 == 5, :);

%%
cd 'D:\EPCAPE071124\FTIR R Software\EPCAPE FTIR Campaign\outputs0100625PM1SolAmmSub40\Pier'
AmmTable = readtable('peakareas-30.csv')

Conc_T_Rearrange.AmmAbs = AmmTable.ammScaling;

X = [mean_ammonium, mean_chloride, mean_nitrate, mean_organics, mean_sulfate];
xNames = {'Ammonium', 'Chloride', 'Nitrate', 'Organics', 'Sulfate'};
y = Conc_T_Rearrange.AmmAbs;
figure('Position',[100 100 2000 400]);  
for i = 1:5
    subplot(1,5,i)
    xi = X(:, i);
    valid = xi > 0.044 & y > 0;
    xi = xi(valid);
    yi = y(valid);
    scatter(xi, yi, 50, 'b', 'filled'); hold on
    p = polyfit(xi, yi, 1);  
    yfit = polyval(p, xi);
    plot(xi, yfit, 'r', 'LineWidth', 2)
    [r, pval] = corr(xi, yi, 'Rows', 'complete');
    text(0.05, 0.95, sprintf('r=%.2f\nm=%.2f\np=%.3f', r, p(1), pval), ...
        'Units', 'normalized', 'VerticalAlignment','top', 'FontSize',10)
    xlabel([xNames{i} ' Mass Concentration (ug/m^3)'])
    ylabel('Ammonium Absorbance')
    grid on
    box on
end

sgtitle('AMS NR Species vs FTIR Ammonium Absorbance', 'FontSize', 14)

%%
cd 'D:\EPCAPE071124\FTIR R Software\EPCAPE FTIR Campaign\outputs0100625PM1SolAmmSub40\Pier'
AmmTable = readtable('peakareas-30.csv')
Conc_T_Rearrange.AmmAbs = AmmTable.ammScaling.*Conc_T_Rearrange.volume./13.8;
X = [mean_ammonium, mean_chloride, mean_nitrate, mean_organics, mean_sulfate];
xNames = {'Ammonium', 'Chloride', 'Nitrate', 'Organics', 'Sulfate'};
y = Conc_T_Rearrange.AmmAbs;

figure('Position',[100 100 2000 400]);  
for i = 1:5
    subplot(1,5,i)
    xi = X(:, i);
    valid = xi > 0 & y > 0;
    xi = xi(valid);
    yi = y(valid);
    scatter(xi, yi, 50, 'b', 'filled'); hold on
    p = polyfit(xi, yi, 1);  
    yfit = polyval(p, xi);
    plot(xi, yfit, 'r', 'LineWidth', 2)
    [r, pval] = corr(xi, yi, 'Rows', 'complete');
    text(0.05, 0.95, sprintf('r=%.2f\nm=%.2f\np=%.3f', r, p(1), pval), ...
        'Units', 'normalized', 'VerticalAlignment','top', 'FontSize',10)
    xlabel([xNames{i} ' Mass Concentration (ug/m^3)'])
    ylabel('Ammonium Absorbance')
    grid on
    box on
end

sgtitle('Normalized To Filter Volume AMS NR Species vs FTIR Ammonium Absorbance', 'FontSize', 14)

Conc_T_Rearrange_Sol = Conc_T_Rearrange;
Conc_T_Rearrange_Sol.Amm = mean_ammonium;
Conc_T_Rearrange_Sol.Sulf = mean_sulfate;
Conc_T_Rearrange_Sol = sortrows(Conc_T_Rearrange_Sol, 'MatchDateTime');

%%
figure(20)
subplot(2,1,1)
hold on
plot(Conc_T_Rearrange_Sol.MatchDateTime',Conc_T_Rearrange_Sol.AmmAbs*6./Conc_T_Rearrange.volume);
plot(Conc_T_Rearrange_Sol.MatchDateTime',Conc_T_Rearrange_Sol.Amm);
legend('Ammonium Absorbance','NR Ammonium','box','off')
box on
grid on
title('Scripps Pier','fontsize',16)
subplot(2,1,2)
plot(Conc_T_Rearrange_Sol.MatchDateTime',Conc_T_Rearrange_Sol.Sulf);
legend('NR Sulfate','box','off')

subplot(2,1,2)
hold on
plot(Conc_T_Rearrange_Sol.MatchDateTime',Conc_T_Rearrange_Sol.AmmAbs*6./Conc_T_Rearrange.volume);
plot(Conc_T_Rearrange_Sol.MatchDateTime',Conc_T_Rearrange_Sol.Amm);
legend('Ammonium Absorbance','NR Ammonium','box','off')
box on
grid on
title('Scripps Pier','fontsize',16)
subplot(2,1,2)
plot(Conc_T_Rearrange_Sol.MatchDateTime',Conc_T_Rearrange_Sol.Sulf);
legend('NR Sulfate','box','off')

x = Conc_T_Rearrange_Sol.Sulf;
y = Conc_T_Rearrange_Sol.AmmAbs;
validIdx = ~isnan(x) & ~isnan(y);
x = x(validIdx);
y = y(validIdx);

%% Figure S9
figure(25)
nexttile(1)
scatter(x, y, 50, 'MarkerFaceColor', [0 0 1], 'MarkerEdgeColor', 'none', ...
    'MarkerFaceAlpha', 0.3); 
hold on;
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, 'b', 'LineWidth', 2); 
[R, P] = corrcoef(x, y);
r_value = R(1,2);
p_value = P(1,2);
text(0.95, 0.05, ...
    {'Scripps Pier', sprintf('r = %.2f, p = %.2f', r_value, p_value)}, ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'bottom', ...
    'Color', 'b', ...
    'FontSize', 12);
xlabel('NR Sulfate (µg/m^3)','fontsize',16);
ylabel('NV Ammonium','fontsize',16);
box on;
grid on;

x = mean_nitrate;
y = mean_ammonium;
validIdx = ~isnan(x) & ~isnan(y);
x = x(validIdx);
y = y(validIdx);

nexttile(2)
scatter(x, y, 50, 'MarkerFaceColor', [0 0 1], 'MarkerEdgeColor', 'none', ...
    'MarkerFaceAlpha', 0.3); 
hold on;
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, 'b', 'LineWidth', 2); 
[R, P] = corrcoef(x, y);
r_value = R(1,2);
p_value = P(1,2);
text(0.95, 0.05, ...
    {'Scripps Pier', sprintf('R = %.2f, p = %.2f', r_value, p_value)}, ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'bottom', ...
    'Color', 'b', ...
    'FontSize', 12);

xlabel('NR Nitrate (µg/m^3)','fontsize',16);
ylabel('NR Ammonium (µg/m^3)','fontsize',16);
box on;
grid on;

nexttile(2)
ylim([0 2.5])