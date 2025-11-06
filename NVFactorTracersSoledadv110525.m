%Author: Christian Pelayo
%Affiliation: Scripps Institution of Oceanography
%Purpose: Calculates correlations of NV PMF factors to tracers at Mt. Soledad
%Makes Figure S3.3, Figure S3.4, and Table S5
%Date Last Edited: 11/05/25
 
%Clear workspace
clear
clc
close all

customColors = [255/255 0 255/255; 0 0 255/255; 255/255 128/255 0; 0 1 0; 0 128/255 128/255];

cd 'C:\PMF\090825PM1Sol'
wavenumber = table2array(readtable('variables.TXT'));
cd 'C:\PMF\100625SolAmmSub30\soln_094'
G_Table = readtable('G_FACTOR.TXT');
F_Table = readtable('F_FACTOR.TXT');
G_Array = table2array(G_Table);
F_Array = table2array(F_Table);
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
Conc_T_Rearrange.G_Factor_4 = G_Array(:,4).*7.2;

%Join FTIR+PMF and XRF
cd 'D:\EPCAPE Correlations'
XRFT = readtable('XRF_data_Idealized_Start.csv');
XRFT.Properties.VariableNames{'DateTimeStartUTC'} = 'MatchDateTime';
Conc_T_Rearrange.Properties.VariableNames{'Start'} = 'MatchDateTime';
JoinedTable = innerjoin(XRFT, Conc_T_Rearrange, 'Keys', 'MatchDateTime');
JoinedTableXRFConcTSoledad = JoinedTable(JoinedTable.Location == 1|JoinedTable.Location == 0,:);

%Join FTIR+PMF and SP2
cd 'D:\EPCAPE Correlations'
load('SP2rBCAppended072224.mat')

rBC_time_dt = datetime(rBC_time, 'ConvertFrom', 'datenum');
rBC_mass(rBC_mass>1000) = NaN;
median_rBC_mass = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);

% Loop through each interval
for i = 1:length(Conc_T_Rearrange.MatchDateTime)
    in_interval = rBC_time_dt >= Conc_T_Rearrange.MatchDateTime(i) & rBC_time_dt <= Conc_T_Rearrange.Stop(i);
    median_rBC_mass(i) = nanmedian(rBC_mass(in_interval));
end

%Join FTIR+PMF and AMS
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

%Join FTIR+PMF and Meteorology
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

%% Figure S3.2
factor_name = 'G_Factor_1';
label_string = 'Factor 4';

q = 0;

figure();
set(gcf, 'Position', [25, 25, 900, 700]);
t = tiledlayout(4, 4, "TileSpacing", "tight");

% Chloride
nexttile(1+q)
x = Conc_T_Rearrange.(factor_name);
y = mean_chloride;
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5]; % grey
    cline = [0.5 0.5 0.5];
else
    cscatter = [0 0 0.5]; % dark blue
    cline = [0 0 0.5];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
ylabel('NR Chloride (μg/m^3)', 'fontsize', 10);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
title('SC','fontsize',16)
hold off;

% Sulfate
nexttile(5+q)
x = Conc_T_Rearrange.(factor_name);
y = mean_sulfate;
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

if r_val < 0.2
    cscatter = [0.5 0.5 0.5];
    cline = [0.5 0.5 0.5];
else
    cscatter = [0 0 0.5];
    cline = [0 0 0.5];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
ylabel('NR Sulfate (μg/m^3)', 'fontsize', 10);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;

% Nitrate
nexttile(9+q)
x = Conc_T_Rearrange.(factor_name);
y = mean_nitrate;
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

if r_val < 0.2
    cscatter = [0.5 0.5 0.5];
    cline = [0.5 0.5 0.5];
else
    cscatter = [0 0 0.5];
    cline = [0 0 0.5];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
ylabel('NR Nitrate (μg/m^3)', 'fontsize', 10);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;

% Ammonium
nexttile(13+q)
x = Conc_T_Rearrange.(factor_name);
y = mean_ammonium;
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

if r_val < 0.2
    cscatter = [0.5 0.5 0.5];
    cline = [0.5 0.5 0.5];
else
    cscatter = [0 0 0.5];
    cline = [0 0 0.5];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
ylabel('NR Ammonium (μg/m^3)', 'fontsize', 10);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;


factor_name = 'G_Factor_2';
label_string = 'Factor 4';

q = 1;

% customColors = [0 0 0.5;    % Dark Blue
%                 0 0.75 1;   % Cyan
%                 1 0.08 0.58;% Hot Pink
%                 0.5 0 0.13; % Dark Red

% Chloride
nexttile(1+q)
x = Conc_T_Rearrange.(factor_name);
y = mean_chloride;
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5]; % grey
    cline = [0.5 0.5 0.5];
else
    cscatter = [0 0.75 1]; % dark blue
    cline = [0 0.75 1];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('NR Chloride (μg/m^3)', 'fontsize', 7);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
title('FF','fontsize',16)
hold off;

% Sulfate
nexttile(5+q)
x = Conc_T_Rearrange.(factor_name);
y = mean_sulfate;
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5]; % grey
    cline = [0.5 0.5 0.5];
else
    cscatter = [0 0.75 1]; % dark blue
    cline = [0 0.75 1];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('NR Sulfate (μg/m^3)', 'fontsize', 7);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;

% Nitrate
nexttile(9+q)
x = Conc_T_Rearrange.(factor_name);
y = mean_nitrate;
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5]; % grey
    cline = [0.5 0.5 0.5];
else
    cscatter = [0 0.75 1]; % dark blue
    cline = [0 0.75 1];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('NR Nitrate (μg/m^3)', 'fontsize', 7);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;

% Ammonium
nexttile(13+q)
x = Conc_T_Rearrange.(factor_name);
y = mean_ammonium;
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5]; % grey
    cline = [0.5 0.5 0.5];
else
    cscatter = [0 0.75 1]; % dark blue
    cline = [0 0.75 1];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('NR Nitrate (μg/m^3)', 'fontsize', 7);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;



factor_name = 'G_Factor_3';
label_string = 'Factor 4';

q = 2;

% customColors = [0 0 0.5;    % Dark Blue
%                 0 0.75 1;   % Cyan
%                 1 0.08 0.58;% Hot Pink
%                 0.5 0 0.13; % Dark Red

% Chloride
nexttile(1+q)
x = Conc_T_Rearrange.(factor_name);
y = mean_chloride;
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5]; % grey
    cline = [0.5 0.5 0.5];
else
    cscatter = [1 0.08 0.58]; % dark blue
    cline = [1 0.08 0.58];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('NR Chloride (μg/m^3)', 'fontsize', 7);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
title('DC','fontsize',16)
hold off;

% Sulfate
nexttile(5+q)
x = Conc_T_Rearrange.(factor_name);
y = mean_sulfate;
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5]; % grey
    cline = [0.5 0.5 0.5];
else
    cscatter = [1 0.08 0.58]; % dark blue
    cline = [1 0.08 0.58];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('NR Sulfate (μg/m^3)', 'fontsize', 7);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;

% Nitrate
nexttile(9+q)
x = Conc_T_Rearrange.(factor_name);
y = mean_nitrate;
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5]; % grey
    cline = [0.5 0.5 0.5];
else
    cscatter = [1 0.08 0.58]; % dark blue
    cline = [1 0.08 0.58];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('NR Nitrate (μg/m^3)', 'fontsize', 7);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;

% Ammonium
nexttile(13+q)
x = Conc_T_Rearrange.(factor_name);
y = mean_ammonium;
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5]; % grey
    cline = [0.5 0.5 0.5];
else
    cscatter = [1 0.08 0.58]; % dark blue
    cline = [1 0.08 0.58];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('NR Nitrate (μg/m^3)', 'fontsize', 7);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;



factor_name = 'G_Factor_4';
label_string = 'Factor 4';

q = 3;

% customColors = [0 0 0.5;    % Dark Blue
%                 0 0.75 1;   % Cyan
%                 1 0.08 0.58;% Hot Pink
%                 0.5 0 0.13; % Dark Red

% Chloride
nexttile(1+q)
x = Conc_T_Rearrange.(factor_name);
y = mean_chloride;
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5]; % grey
    cline = [0.5 0.5 0.5];
else
    cscatter = [0.5 0 0.13]; % dark blue
    cline = [0.5 0 0.13];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('NR Chloride (μg/m^3)', 'fontsize', 7);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
title('BB','fontsize',16)
hold off;

% Sulfate
nexttile(5+q)
x = Conc_T_Rearrange.(factor_name);
y = mean_sulfate;
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5]; % grey
    cline = [0.5 0.5 0.5];
else
    cscatter = [0.5 0 0.13]; % dark blue
    cline = [0.5 0 0.13];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('NR Sulfate (μg/m^3)', 'fontsize', 7);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;

% Nitrate
nexttile(9+q)
x = Conc_T_Rearrange.(factor_name);
y = mean_nitrate;
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5]; % grey
    cline = [0.5 0.5 0.5];
else
    cscatter = [0.5 0 0.13]; % dark blue
    cline = [0.5 0 0.13];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('NR Nitrate (μg/m^3)', 'fontsize', 7);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;

% Ammonium
nexttile(13+q)
x = Conc_T_Rearrange.(factor_name);
y = mean_ammonium;
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5]; % grey
    cline = [0.5 0.5 0.5];
else
    cscatter = [0.5 0 0.13]; % dark blue
    cline = [0.5 0 0.13];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('NR Nitrate (μg/m^3)', 'fontsize', 7);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;

xlabel('Mt. Soledad <1 μm Mass Concentration (μg/m^3)                                                                                                                              ', 'fontsize', 12);
%sgtitle('Mt. Soledad <1 μm','fontsize',12,'fontweight','bold')

for idx = 9:12
    nexttile(idx)
    ylim([0 2.5])
end

% Tiles 1,5,9,13 → xlim [0 3]
for idx = [1, 5, 9, 13]
    nexttile(idx)
    xlim([0 3])
end

% Tiles 2,6,10,14 → xlim [0 2]
for idx = [2, 6, 10, 14]
    nexttile(idx)
    xlim([0 2])
end

% Tiles 3,7,11,15 → xlim [0 2.5]
for idx = [3, 7, 11, 15]
    nexttile(idx)
    xlim([0 2.5])
end

% Tiles 4,8,12,16 → xlim [0 4]
for idx = [4, 8, 12, 16]
    nexttile(idx)
    xlim([0 4])
end

% Tiles 1-4 → ylim [0 0.15]
for idx = 1:4
    nexttile(idx)
    ylim([0 0.15])
end

% Tiles 5-8 → ylim [0 4]
for idx = 5:8
    nexttile(idx)
    ylim([0 4])
end

% Tiles 9-12 → ylim [0 2.5]
for idx = 9:12
    nexttile(idx)
    ylim([0 2.5])
end

% Tiles 13-16 → ylim [0 1.5]
for idx = 13:16
    nexttile(idx)
    ylim([0 1.5])
end

for idx = 1:12
    nexttile(idx)
    xticklabels('')
end

tilesToClear = [2 3 4 6 7 8 10 11 12 14 15 16];

for idx = tilesToClear
    nexttile(idx)
    yticklabels('')
end

for idx = 1:16
    nexttile(idx)
    grid off
end 
%% Figure S3.4

%
%START
factor_name = 'G_Factor_1';
label_string = 'Factor 4';

q = 0;

figure();
set(gcf, 'Position', [25, 25, 1000, 1600]);
t = tiledlayout(6, 4, "TileSpacing", "tight");


% rBC
nexttile(1+q)
x = Conc_T_Rearrange.(factor_name);
y = median_rBC_mass;
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

if r_val < 0.2
    cscatter = [0.5 0.5 0.5];
    cline = [0.5 0.5 0.5];
else
    cscatter = [0 0 0.5];
    cline = [0 0 0.5];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
ylabel('rBC (ng/m^3)', 'fontsize', 12);
title('SC','fontsize',16)
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;

% XRF S
nexttile(5+q)
x = JoinedTableXRFConcTSoledad.(factor_name);
y = JoinedTableXRFConcTSoledad.S;
y2 = JoinedTableXRFConcTSoledad.SUnc;
% y = JoinedTableXRFConcTSoledad.V;
% y2 = JoinedTableXRFConcTSoledad.VUnc;
idx = y > 3 * y2;
x = x(idx);
y = y(idx);
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

if r_val < 0.2
    cscatter = [0.5 0.5 0.5];
    cline = [0.5 0.5 0.5];
else
    cscatter = [0 0 0.5];
    cline = [0 0 0.5];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
ylabel('XRF S (μg/m^3)', 'fontsize', 12);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;

% XRF Sea Salt
nexttile(9+q)
x = JoinedTableXRFConcTSoledad.(factor_name);
y = JoinedTableXRFConcTSoledad.seasalt;
y2 = JoinedTableXRFConcTSoledad.seasaltUnc;
idx = y > 3 * y2;
x = x(idx);
y = y(idx);
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

if r_val < 0.2
    cscatter = [0.5 0.5 0.5];
    cline = [0.5 0.5 0.5];
else
    cscatter = [0 0 0.5];
    cline = [0 0 0.5];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
ylabel('XRF Sea Salt (μg/m^3)', 'fontsize', 10);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;

% XRF Dust
nexttile(13+q)
x = JoinedTableXRFConcTSoledad.(factor_name);
y = JoinedTableXRFConcTSoledad.dust;
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

if r_val < 0.2
    cscatter = [0.5 0.5 0.5];
    cline = [0.5 0.5 0.5];
else
    cscatter = [0 0 0.5];
    cline = [0 0 0.5];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
ylabel('XRF Dust (μg/m^3)', 'fontsize', 12);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;



% XRF nssK
nexttile(17+q)
x = JoinedTableXRFConcTSoledad.(factor_name);
y = JoinedTableXRFConcTSoledad.nssK;
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5];
    cline = [0.5 0.5 0.5];
else
    cscatter = [0 0 0.5];
    cline = [0 0 0.5];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
ylabel('XRF nssK (μg/m^3)', 'fontsize', 12);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;

% XRF Br
nexttile(21+q)
x = JoinedTableXRFConcTSoledad.(factor_name);
y = JoinedTableXRFConcTSoledad.Br;
y2 = JoinedTableXRFConcTSoledad.BrUnc;
idx = y > 3 * y2;
x = x(idx);
y = y(idx);
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

if r_val < 0.2
    cscatter = [0.5 0.5 0.5];
    cline = [0.5 0.5 0.5];
else
    cscatter = [0 0 0.5];
    cline = [0 0 0.5];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
ylabel('XRF Br (μg/m^3)', 'fontsize', 12);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;

xlabel('                                                                                                                                      Mt. Soledad <1 μm Mass Concentration (μg/m^3)', 'fontsize', 12);

% % XRF Br
% nexttile(25+q)
% x = JoinedTableXRFConcTSoledad.(factor_name);
% y = JoinedTableXRFConcTSoledad.V;
% y2 = JoinedTableXRFConcTSoledad.VUnc;
% idx = y > 3 * y2;
% x = x(idx);
% y = y(idx);
% nanIdx = isnan(x) | isnan(y);
% x = x(~nanIdx);
% y = y(~nanIdx);
% adl = x > 0.01;
% x = x(adl);
% y = y(adl);
% [R, P] = corrcoef(x, y);
% r_val = R(1,2);
% 
% if r_val < 0.2
%     cscatter = [0.5 0.5 0.5];
%     cline = [0.5 0.5 0.5];
% else
%     cscatter = [0 0 0.5];
%     cline = [0 0 0.5];
% end
% 
% scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
% ylabel('XRF V (μg/m^3)', 'fontsize', 12);
% hold on; box on; grid on
% p = polyfit(x, y, 1);
% yfit = polyval(p, x);
% plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
% text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
%     'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);

%
%START
factor_name = 'G_Factor_2';
label_string = 'Factor 4';

q = 1;


% rBC
nexttile(1+q)
x = Conc_T_Rearrange.(factor_name);
y = median_rBC_mass;
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5]; % grey
    cline = [0.5 0.5 0.5];
else
    cscatter = [0 0.75 1]; % dark blue
    cline = [0 0.75 1];
end

title('FF','fontsize',16)
scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('rBC (ng/m^3)', 'fontsize', 7);
title('FF','fontsize',16)
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;

% XRF S
nexttile(5+q)
x = JoinedTableXRFConcTSoledad.(factor_name);
y = JoinedTableXRFConcTSoledad.S;
y2 = JoinedTableXRFConcTSoledad.SUnc;
idx = y > 3 * y2;
x = x(idx);
y = y(idx);
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5]; % grey
    cline = [0.5 0.5 0.5];
else
    cscatter = [0 0.75 1]; % dark blue
    cline = [0 0.75 1];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('XRF S (μg/m^3)', 'fontsize', 7);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;

% XRF Sea Salt
nexttile(9+q)
x = JoinedTableXRFConcTSoledad.(factor_name);
y = JoinedTableXRFConcTSoledad.seasalt;
y2 = JoinedTableXRFConcTSoledad.seasaltUnc;
idx = y > 3 * y2;
x = x(idx);
y = y(idx);
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5]; % grey
    cline = [0.5 0.5 0.5];
else
    cscatter = [0 0.75 1]; % dark blue
    cline = [0 0.75 1];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('XRF Sea Salt (μg/m^3)', 'fontsize', 7);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;

% XRF Dust
nexttile(13+q)
x = JoinedTableXRFConcTSoledad.(factor_name);
y = JoinedTableXRFConcTSoledad.dust;
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5]; % grey
    cline = [0.5 0.5 0.5];
else
    cscatter = [0 0.75 1]; % dark blue
    cline = [0 0.75 1];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('XRF Dust (μg/m^3)', 'fontsize', 7);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;



% XRF nssK
nexttile(17+q)
x = JoinedTableXRFConcTSoledad.(factor_name);
y = JoinedTableXRFConcTSoledad.nssK;
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5]; % grey
    cline = [0.5 0.5 0.5];
else
    cscatter = [0 0.75 1]; % dark blue
    cline = [0 0.75 1];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('XRF nssK (μg/m^3)', 'fontsize', 7);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;

% XRF Br
nexttile(21+q)
x = JoinedTableXRFConcTSoledad.(factor_name);
y = JoinedTableXRFConcTSoledad.Br;
y2 = JoinedTableXRFConcTSoledad.BrUnc;
idx = y > 3 * y2;
x = x(idx);
y = y(idx);
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5]; % grey
    cline = [0.5 0.5 0.5];
else
    cscatter = [0 0.75 1]; % dark blue
    cline = [0 0.75 1];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('XRF Br (μg/m^3)', 'fontsize', 7);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;

%xlabel('Factor Mass Concentration (μg/m^3)', 'fontsize', 8);

% % XRF Br
% nexttile(25+q)
% x = JoinedTableXRFConcTSoledad.(factor_name);
% y = JoinedTableXRFConcTSoledad.V;
% y2 = JoinedTableXRFConcTSoledad.VUnc;
% idx = y > 3 * y2;
% x = x(idx);
% y = y(idx);
% nanIdx = isnan(x) | isnan(y);
% x = x(~nanIdx);
% y = y(~nanIdx);
% adl = x > 0.01;
% x = x(adl);
% y = y(adl);
% [R, P] = corrcoef(x, y);
% r_val = R(1,2);
% 
% if r_val < 0.2
%     cscatter = [0.5 0.5 0.5];
%     cline = [0.5 0.5 0.5];
% else
%     cscatter = [0 0 0.5];
%     cline = [0 0 0.5];
% end
% 
% scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
% %ylabel('XRF V (μg/m^3)', 'fontsize', 12);
% hold on; box on; grid on
% p = polyfit(x, y, 1);
% yfit = polyval(p, x);
% plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
% text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
%     'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
%
%START
factor_name = 'G_Factor_3';
label_string = 'Factor 4';

q = 2;



% rBC
nexttile(1+q)
x = Conc_T_Rearrange.(factor_name);
y = median_rBC_mass;
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5]; % grey
    cline = [0.5 0.5 0.5];
else
    cscatter = [1 0.08 0.58]; % dark blue
    cline = [1 0.08 0.58];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('rBC (ng/m^3)', 'fontsize', 7);
title('DC','fontsize',16)
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;

% XRF S
nexttile(5+q)
x = JoinedTableXRFConcTSoledad.(factor_name);
y = JoinedTableXRFConcTSoledad.S;
y2 = JoinedTableXRFConcTSoledad.SUnc;
idx = y > 3 * y2;
x = x(idx);
y = y(idx);
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5]; % grey
    cline = [0.5 0.5 0.5];
else
    cscatter = [1 0.08 0.58]; % dark blue
    cline = [1 0.08 0.58];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('XRF S (μg/m^3)', 'fontsize', 7);

hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;

% XRF Sea Salt
nexttile(9+q)
x = JoinedTableXRFConcTSoledad.(factor_name);
y = JoinedTableXRFConcTSoledad.seasalt;
y2 = JoinedTableXRFConcTSoledad.seasaltUnc;
idx = y > 3 * y2;
x = x(idx);
y = y(idx);
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5]; % grey
    cline = [0.5 0.5 0.5];
else
    cscatter = [1 0.08 0.58]; % dark blue
    cline = [1 0.08 0.58];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('XRF Sea Salt (μg/m^3)', 'fontsize', 7);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;

% XRF Dust
nexttile(13+q)
x = JoinedTableXRFConcTSoledad.(factor_name);
y = JoinedTableXRFConcTSoledad.dust;
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5]; % grey
    cline = [0.5 0.5 0.5];
else
    cscatter = [1 0.08 0.58]; % dark blue
    cline = [1 0.08 0.58];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('XRF Dust (μg/m^3)', 'fontsize', 7);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;



% XRF nssK
nexttile(17+q)
x = JoinedTableXRFConcTSoledad.(factor_name);
y = JoinedTableXRFConcTSoledad.nssK;
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5]; % grey
    cline = [0.5 0.5 0.5];
else
    cscatter = [1 0.08 0.58]; % dark blue
    cline = [1 0.08 0.58];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('XRF nssK (μg/m^3)', 'fontsize', 7);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;

% XRF Br
nexttile(21+q)
x = JoinedTableXRFConcTSoledad.(factor_name);
y = JoinedTableXRFConcTSoledad.Br;
y2 = JoinedTableXRFConcTSoledad.BrUnc;
idx = y > 3 * y2;
x = x(idx);
y = y(idx);
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5]; % grey
    cline = [0.5 0.5 0.5];
else
    cscatter = [1 0.08 0.58]; % dark blue
    cline = [1 0.08 0.58];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('XRF Br (μg/m^3)', 'fontsize', 7);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;

%xlabel('Factor Mass Concentration (μg/m^3)', 'fontsize', 8);

% % XRF Br
% nexttile(25+q)
% x = JoinedTableXRFConcTSoledad.(factor_name);
% y = JoinedTableXRFConcTSoledad.V;
% y2 = JoinedTableXRFConcTSoledad.VUnc;
% idx = y > 3 * y2;
% x = x(idx);
% y = y(idx);
% nanIdx = isnan(x) | isnan(y);
% x = x(~nanIdx);
% y = y(~nanIdx);
% adl = x > 0.01;
% x = x(adl);
% y = y(adl);
% [R, P] = corrcoef(x, y);
% r_val = R(1,2);
% 
% if r_val < 0.2
%     cscatter = [0.5 0.5 0.5];
%     cline = [0.5 0.5 0.5];
% else
%     cscatter = [0 0 0.5];
%     cline = [0 0 0.5];
% end
% 
% scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
% %ylabel('XRF V (μg/m^3)', 'fontsize', 12);
% hold on; box on; grid on
% p = polyfit(x, y, 1);
% yfit = polyval(p, x);
% plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
% text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
%     'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);

%
%START
factor_name = 'G_Factor_4';
label_string = 'Factor 4';

q = 3;



% rBC
nexttile(1+q)
x = Conc_T_Rearrange.(factor_name);
y = median_rBC_mass;
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5]; % grey
    cline = [0.5 0.5 0.5];
else
    cscatter = [0.5 0 0.13]; % dark blue
    cline = [0.5 0 0.13];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('rBC (ng/m^3)', 'fontsize', 7);
title('BB','fontsize',16)
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;

% XRF S
nexttile(5+q)
x = JoinedTableXRFConcTSoledad.(factor_name);
y = JoinedTableXRFConcTSoledad.S;
y2 = JoinedTableXRFConcTSoledad.SUnc;
idx = y > 3 * y2;
x = x(idx);
y = y(idx);
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5]; % grey
    cline = [0.5 0.5 0.5];
else
    cscatter = [0.5 0 0.13]; % dark blue
    cline = [0.5 0 0.13];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('XRF S (μg/m^3)', 'fontsize', 7);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;

% XRF Sea Salt
nexttile(9+q)
x = JoinedTableXRFConcTSoledad.(factor_name);
y = JoinedTableXRFConcTSoledad.seasalt;
y2 = JoinedTableXRFConcTSoledad.seasaltUnc;
idx = y > 3 * y2;
x = x(idx);
y = y(idx);
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5]; % grey
    cline = [0.5 0.5 0.5];
else
    cscatter = [0.5 0 0.13]; % dark blue
    cline = [0.5 0 0.13];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('XRF Sea Salt (μg/m^3)', 'fontsize', 7);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;

% XRF Dust
nexttile(13+q)
x = JoinedTableXRFConcTSoledad.(factor_name);
y = JoinedTableXRFConcTSoledad.dust;
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5]; % grey
    cline = [0.5 0.5 0.5];
else
    cscatter = [0.5 0 0.13]; % dark blue
    cline = [0.5 0 0.13];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('XRF Dust (μg/m^3)', 'fontsize', 7);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;



% XRF nssK
nexttile(17+q)
x = JoinedTableXRFConcTSoledad.(factor_name);
y = JoinedTableXRFConcTSoledad.nssK;
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5]; % grey
    cline = [0.5 0.5 0.5];
else
    cscatter = [0.5 0 0.13]; % dark blue
    cline = [0.5 0 0.13];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('XRF nssK (μg/m^3)', 'fontsize', 7);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;

% XRF Br
nexttile(21+q)
x = JoinedTableXRFConcTSoledad.(factor_name);
y = JoinedTableXRFConcTSoledad.Br;
y2 = JoinedTableXRFConcTSoledad.BrUnc;
idx = y > 3 * y2;
x = x(idx);
y = y(idx);
nanIdx = isnan(x) | isnan(y);
x = x(~nanIdx);
y = y(~nanIdx);
adl = x > 0.01;
x = x(adl);
y = y(adl);
[R, P] = corrcoef(x, y);
r_val = R(1,2);

% Color decision
if r_val < 0.2
    cscatter = [0.5 0.5 0.5]; % grey
    cline = [0.5 0.5 0.5];
else
    cscatter = [0.5 0 0.13]; % dark blue
    cline = [0.5 0 0.13];
end

scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
%ylabel('XRF Br (μg/m^3)', 'fontsize', 7);
hold on; box on; grid on
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
    'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
hold off;

%xlabel('Mass Concentration (μg/m^3)', 'fontsize', 8);

% % XRF Br
% nexttile(25+q)
% x = JoinedTableXRFConcTSoledad.(factor_name);
% y = JoinedTableXRFConcTSoledad.V;
% y2 = JoinedTableXRFConcTSoledad.VUnc;
% idx = y > 3 * y2;
% x = x(idx);
% y = y(idx);
% nanIdx = isnan(x) | isnan(y);
% x = x(~nanIdx);
% y = y(~nanIdx);
% adl = x > 0.01;
% x = x(adl);
% y = y(adl);
% [R, P] = corrcoef(x, y);
% r_val = R(1,2);
% 
% if r_val < 0.2
%     cscatter = [0.5 0.5 0.5];
%     cline = [0.5 0.5 0.5];
% else
%     cscatter = [0 0 0.5];
%     cline = [0 0 0.5];
% end
% 
% scatter(x, y, 36, cscatter, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeAlpha', 0.5);
% %ylabel('XRF V (μg/m^3)', 'fontsize', 12);
% hold on; box on; grid on
% p = polyfit(x, y, 1);
% yfit = polyval(p, x);
% plot(x, yfit, '-', 'Color', cline, 'LineWidth', 2);
% text(0.05, 1, ['R=', num2str(round(r_val,2)), ', p=', num2str(round(P(1,2),2)), ', n=', num2str(length(x))], ...
%     'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 10);
% xlabel('Mt. Soledad <1 μm Mass Concentration (μg/m^3)                                                                                                                                    ', 'fontsize', 12);

factor_name = 'G_Factor_1';
label_string = 'Factor 4';

for idx = 1:20
    nexttile(idx)
    xticklabels('')
end

tilesToClear = [2 3 4 6 7 8 10 11 12 14 15 16 18 19 20 22 23 24];

for idx = tilesToClear
    nexttile(idx)
    yticklabels('')
end

for idx = 5:8
    nexttile(idx)
    ylim([0 0.8])
end

for idx = 9:12
    nexttile(idx)
    ylim([0 1.2])
end

for idx = 13:16
    nexttile(idx)
    ylim([0 2.4])
end

for idx = 17:20
    nexttile(idx)
    ylim([0 0.1])
end

for idx = 21:24
    nexttile(idx)
    ylim([0 .01])
end

% for idx = 25:28
%     nexttile(idx)
%     ylim([0 0.001])
% end

for idx = 1:24
    nexttile(idx)
    grid off
end 

%% Table S5
% Extract the variables of interest
Gvars = {'G_Factor_1', 'G_Factor_2', 'G_Factor_3', 'G_Factor_4'};
Gdata = Conc_T_Rearrange{:, Gvars};

% Calculate the mean of each column
Gmean = nanmean(Gdata, 1);  % 1 for column-wise mean, ignores NaNs

% Normalize to percent
Gpercent = (Gmean / sum(Gmean)) * 100;

% Display results
disp('Mean of G_Factor variables:');
disp(Gmean);

disp('Normalized to percent:');
disp(Gpercent);
