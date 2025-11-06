%Author: Christian Pelayo
%Affiliation: Scripps Institution of Oceanography
%Purpose: Calculates NV Ammonium and compares NV Ammonium to NR Sulfate and
%NR Ammonium to NR Nitrate
%Makes Figure S9
%Date Last Edited: 11/05/25

clear
clc
close all

%Pie charts
customColors = [255/255 0 255/255; 0 0 255/255; 255/255 128/255 0; 0 1 0; 0 128/255 128/255];

%Get wavenumber
cd 'C:\PMF\090825PM1Sol'
wavenumber = table2array(readtable('variables.TXT'));

%Getting factors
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

sgtitle('Ammonium Subtracted Soledad <1.0 µm 4 Factor Solution'); % Set a global title for all subplots

figure('Position', [25, 25, 1800, 300]);
numRows = size(1,4); % Number of rows in F_Array
for i = 1:4
    subplot(1,4, i); % Create a subplot for each row
    plot(wavenumber, F_Array(i, :),'linewidth',2); % Plot the wavenumber against the current row of F_Array
    xlabel('Wavenumber');
    ylabel('Absorbance');
    title(['Factor ', num2str(i)]); % Title of each plot with row number
    set(gca, 'XDir', 'reverse'); % Reverse the direction of the x-axis
    grid on
    box on
end

sgtitle('Ammonium Subtracted Soledad <0.5 µm 4 Factor Solution'); % Set a global title for all subplots

%%
%Join FTIR and PMF
%cd 'D:\EPCAPE Week 100724\100924'
cd 'D:\EPCAPE Correlations'
%ConcT = readtable('EPCAPE_FTIR_Actual_Times_100824.csv');
%Conc_T = readtable('Conc_T_NoHydrates_100924.csv');
Conc_T = readtable('FTIRLibraryReuploadConc072924 - UCSDLibraryUploadBDL=0KeepUnidAlc1AcidSTDRep073024.csv');

cd 'C:\PMF\100625SolAmmSub30'
fid = fopen('samples.txt', 'r');
samplenames = textscan(fid, '%s', 'Delimiter', '\n');
samplenames = samplenames{1};

% Find the matching rows based on FilterName in samplenames
[isMatch, idx] = ismember(samplenames, Conc_T.FilterID);

% Keep only rows that have a match, and rearrange them according to samplenames
Conc_T_Rearrange = Conc_T(idx(isMatch), :);
Conc_T_Rearrange.G_Factor_1 = G_Array(:,1).*11.5;
Conc_T_Rearrange.G_Factor_2 = G_Array(:,2).*5.43;
Conc_T_Rearrange.G_Factor_3 = G_Array(:,3).*6.36;
Conc_T_Rearrange.G_Factor_4 = G_Array(:,4).*5.2; %UPDATED TO FOUR FACTOR PM1
%Conc_T_Rearrange.G_Factor_5 = G_Array(:,5).*4.51;

%%
%Join FTIR+PMF and XRF
cd 'D:\EPCAPE Correlations'
XRFT = readtable('XRF_data_Idealized_Start.csv');

% Assuming XRFT and PM1TFiltered are your tables
% and their datetime variables are DateTimeStartUTC and Start, respectively

% Convert datetime variables to a common name if necessary
XRFT.Properties.VariableNames{'DateTimeStartUTC'} = 'MatchDateTime';
Conc_T_Rearrange.Properties.VariableNames{'Start'} = 'MatchDateTime';

% Perform the inner join
JoinedTable = innerjoin(XRFT, Conc_T_Rearrange, 'Keys', 'MatchDateTime');
JoinedTableXRFConcTSoledad = JoinedTable(JoinedTable.Location == 1|JoinedTable.Location == 0,:);
%JoinedTableXRFConcTSoledad = JoinedTable; %CHANGE THIS
%%
% Normalize factor and plot
% Assuming G_Factor_sorted is your 318x4 array

% Normalize each row to the sum of its elements
rowSums = sum(G_Array, 2);
G_Factor_normalized = G_Array ./ rowSums * 100;

G_Factor_sorted2(:, 1) = G_Array(:, 1).*9.92;%FF1 %THESE ARE NONSENSE NUMBERS 07/14/25
G_Factor_sorted2(:, 2) = G_Array(:, 3).*5.25;%FF2
G_Factor_sorted2(:, 3) = G_Array(:, 2).*6.33;%Marine
G_Factor_sorted2(:, 4) = G_Array(:, 4).*5.25;%Biogenic
%G_Factor_sorted2(:, 5) = G_Array(:, 3).*5.56;%Biomass

Date = Conc_T_Rearrange.MatchDateTime;

G_Factor_mean = nanmean(G_Factor_sorted2);
PM1G_Factor_Mean = G_Factor_mean;

% % Step 1: Compute the mean of each column
% mean_row = mean(G_Factor_sorted2, 1);
% 
% % Step 2: Normalize the resulting row as percentages
% normalized_row = (mean_row / sum(mean_row)) * 100;

%%
%Join FTIR+PMF and SP2
cd 'D:\EPCAPE Correlations'
% SP2 rBC
load('SP2rBCAppended072224.mat')

rBC_time_dt = datetime(rBC_time, 'ConvertFrom', 'datenum');
rBC_mass(rBC_mass>1000) = NaN;
median_rBC_mass = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);

% Loop through each interval
for i = 1:length(Conc_T_Rearrange.MatchDateTime)
    % Find the indices of rBC_time_dt that fall within the current interval
    in_interval = rBC_time_dt >= Conc_T_Rearrange.MatchDateTime(i) & rBC_time_dt <= Conc_T_Rearrange.Stop(i);
    
    % Calculate the nanmean of rBC_mass for the current interval
    median_rBC_mass(i) = nanmedian(rBC_mass(in_interval));
end

%%
%Join FTIR+PMF and AMS
% AMS
load('AMSJunkedRemoved091724.mat');
% Logical index for elements where incloud_class_AMS is not equal to 1
% valid_indices = incloud_class_AMS ~= 1;

% Apply the index to each array to keep only the valid data
% ammonium = ammonium(valid_indices);
% chloride = chloride(valid_indices);
% nitrate = nitrate(valid_indices);
% organics = organics(valid_indices);
% sulfate = sulfate(valid_indices);
% AMS_time = AMS_time(valid_indices);
% AMS_time_dt = datetime(AMS_time, 'ConvertFrom', 'datenum');

% Initialize arrays to store the nanmeans for each interval
mean_ammonium = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
mean_chloride = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
mean_nitrate = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
mean_organics = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
mean_sulfate = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);

% Loop through each interval
for i = 1:length(Conc_T_Rearrange.MatchDateTime)
    % Find the indices of AMS_time_dt that fall within the current interval
    in_interval = AMSTime >= Conc_T_Rearrange.MatchDateTime(i) & AMSTime <= Conc_T_Rearrange.Stop(i);
    
    % Calculate the nanmean for each variable in the current interval
    mean_ammonium(i) = nanmean(AMSAmmoniumMeanCVI(in_interval));
    mean_chloride(i) = nanmean(AMSChlorideMeanCVI(in_interval));
    mean_nitrate(i) = nanmean(AMSNitrateMeanCVI(in_interval));
    mean_organics(i) = nanmean(AMSOrganicsMeanCVI(in_interval));
    mean_sulfate(i) = nanmean(AMSSulfateMeanCVI(in_interval));
end

%%
%Join FTIR+PMF and AMS
% Meteorology
MetT = readtable('EPCAPEAppendedMeteorology072324.csv');
Met_Time = MetT.Time;
Wind_Speed = MetT.Wind_Speed_Average;
Air_Temp = MetT.Air_Temperature;
RH = MetT.Relative_Humidity;

% Initialize arrays to store the nanmeans for each interval
mean_Wind_Speed = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
mean_Air_Temp = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
mean_RH = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);

% Loop through each interval
for i = 1:length(Conc_T_Rearrange.MatchDateTime)
    % Find the indices of Met_Time that fall within the current interval
    in_interval = Met_Time >= Conc_T_Rearrange.MatchDateTime(i) & Met_Time <= Conc_T_Rearrange.Stop(i);
    
    % Calculate the nanmean for each variable in the current interval
    mean_Wind_Speed(i) = nanmean(Wind_Speed(in_interval));
    mean_Air_Temp(i) = nanmean(Air_Temp(in_interval));
    mean_RH(i) = nanmean(RH(in_interval));
end

% %%
% Join FTIR+PMF and Ozone
% cd 'D:\EPCAPE Correlations'
% 
% TOzone = readtable('Raw_CPC_Ozone_021423_021524_Flagged_100724.csv');
% OzoneTime = TOzone.Time;
% mean_ozone = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
% 
% % Loop through each interval
% for i = 1:length(Conc_T_Rearrange.MatchDateTime)
%     % Find the indices of AMS_time_dt that fall within the current interval
%     in_interval = OzoneTime >= Conc_T_Rearrange.MatchDateTime(i) & OzoneTime <= Conc_T_Rearrange.Stop(i);
%     
%     % Calculate the nanmean for each variable in the current interval
%     mean_ozone(i) = nanmedian(TOzone.Ozone_Concentration(in_interval));
% 
% end

%%
% Join FTIR+PMF and Radiation
cd 'D:\EPCAPE Correlations'

%TOzone = readtable('Raw_CPC_Ozone_021423_021524_Flagged_100724.csv');
load('EPCSKYRAD100824.mat')
mean_shortdn = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
skyrad_time = datetime(skyrad_time, 'TimeZone', '');
% Loop through each interval
for i = 1:length(Conc_T_Rearrange.MatchDateTime)
    % Find the indices of AMS_time_dt that fall within the current interval
    in_interval = skyrad_time >= Conc_T_Rearrange.MatchDateTime(i) & skyrad_time <= Conc_T_Rearrange.Stop(i);
    
    % Calculate the nanmean for each variable in the current interval
    mean_shortdn(i) = nanmean(dnshort(in_interval));

end

%%
% Join FTIR+PMF and ARMTRAJ
cd 'D:\EPCAPE Correlations'

TTraj = readtable('EPCAPE_trajectory_cluster_UTC_updated.csv');

Start = Conc_T_Rearrange.MatchDateTime;
Stop = Conc_T_Rearrange.Stop;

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

Conc_T1 = Conc_T_Rearrange(ARMTRAJ58 == 1, :);
Conc_T2 = Conc_T_Rearrange(ARMTRAJ58 == 2, :);
Conc_T3 = Conc_T_Rearrange(ARMTRAJ58 == 3, :);
Conc_T4 = Conc_T_Rearrange(ARMTRAJ58 == 4, :);
Conc_T5 = Conc_T_Rearrange(ARMTRAJ58 == 5, :);

array_48_52 = Conc_T1{:, 46:49};
% Calculate the mean of each column
mean_array = mean(array_48_52, 'omitnan');  % 'omitnan' ignores NaN values
mean_array_percent = (mean_array / sum(mean_array)) * 100;

arrayappended = [mean_array_percent];

array_48_52 = Conc_T2{:, 46:49};
% Calculate the mean of each column
mean_array = mean(array_48_52, 'omitnan');  % 'omitnan' ignores NaN values
mean_array_percent = (mean_array / sum(mean_array)) * 100;

arrayappended = [arrayappended;mean_array_percent];

array_48_52 = Conc_T3{:, 46:49};
% Calculate the mean of each column
mean_array = mean(array_48_52, 'omitnan');  % 'omitnan' ignores NaN values
mean_array_percent = (mean_array / sum(mean_array)) * 100;

arrayappended = [arrayappended;mean_array_percent];

array_48_52 = Conc_T4{:, 46:49};
% Calculate the mean of each column
mean_array = mean(array_48_52, 'omitnan');  % 'omitnan' ignores NaN values
mean_array_percent = (mean_array / sum(mean_array)) * 100;

arrayappended = [arrayappended;mean_array_percent];

array_48_52 = Conc_T5{:, 46:49};
% Calculate the mean of each column
mean_array = mean(array_48_52, 'omitnan');  % 'omitnan' ignores NaN values
mean_array_percent = (mean_array / sum(mean_array)) * 100;

arrayappended = [arrayappended;mean_array_percent];
arrayappendedcheck = arrayappended(:, [1, 4, 2, 3, 5:end]);

%Factor 1 is FF1
%Factor 4 is FF2
%Factor 2 is marine
%Factor 3 is BB
%Factor 5 is biogenic

%
figure()
bar(arrayappendedcheck, 'stacked','barwidth',1);
%xlabel('Month','fontsize',16);
ylabel('Normalized Factor Strength (%)','fontsize',16);
title('PMF % By ARMTRAJSFC FT','fontsize',16);
legend('SC', 'FF', 'Salton Sea', 'Biomass Burning','Biogenic', 'Location', 'northoutside', 'Orientation', 'horizontal','fontsize',16);
xticks(1:12);
xticklabels({'Coastal-NW' 'LA-LB' 'Southerly' 'Easterly' 'Westerly'});
ylim([0 100])
xlim([0.5 5.5])
set(gca, 'FontSize', 14);  % Adjust font size as needed

%%
% ARMTRAJ extra code
cd 'D:\EPCAPE Correlations'

TTraj = readtable('EPCAPE_trajectory_cluster_UTC_updated.csv');
Start = Conc_T_Rearrange.MatchDateTime;
Stop = Conc_T_Rearrange.Stop;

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

Conc_T1 = Conc_T_Rearrange(ARMTRAJ58 == 1, :);
Conc_T2 = Conc_T_Rearrange(ARMTRAJ58 == 2, :);
Conc_T3 = Conc_T_Rearrange(ARMTRAJ58 == 3, :);
Conc_T4 = Conc_T_Rearrange(ARMTRAJ58 == 4, :);
Conc_T5 = Conc_T_Rearrange(ARMTRAJ58 == 5, :);
Conc_T6 = Conc_T_Rearrange;

%%
cd 'D:\EPCAPE071124\FTIR R Software\EPCAPE FTIR Campaign\outputs0100625PM1SolAmmSub40'
AmmTable = readtable('peakareas-30.csv')

Conc_T_Rearrange.AmmAbs = AmmTable.ammScaling;

% x variables
X = [mean_ammonium, mean_chloride, mean_nitrate, mean_organics, mean_sulfate];
xNames = {'Ammonium', 'Chloride', 'Nitrate', 'Organics', 'Sulfate'};
y = Conc_T_Rearrange.AmmAbs;

% Create figure
figure('Position',[100 100 2000 400]); % wide figure for 5 subplots

for i = 1:5
    subplot(1,5,i)
    
    xi = X(:, i);
    
    % Keep only positive values
    valid = xi > 0 & y > 0;
    xi = xi(valid);
    yi = y(valid);
    
    % Scatter plot
    scatter(xi, yi, 50, 'b', 'filled'); hold on
    
    % Line of best fit (linear)
    p = polyfit(xi, yi, 1); % p(1)=slope, p(2)=intercept
    yfit = polyval(p, xi);
    plot(xi, yfit, 'r', 'LineWidth', 2)
    
    % Calculate r and p-value
    [r, pval] = corr(xi, yi, 'Rows', 'complete');
    
    % Display r, m, p in top left corner
    text(0.05, 0.95, sprintf('r=%.2f\nm=%.2f\np=%.3f', r, p(1), pval), ...
        'Units', 'normalized', 'VerticalAlignment','top', 'FontSize',10)
    
    xlabel([xNames{i} ' Mass Concentration (ug/m^3)'])
    ylabel('Ammonium Absorbance')
    grid on
    box on
end

sgtitle('AMS NR Species vs FTIR Ammonium Absorbance', 'FontSize', 14)

%%
cd 'D:\EPCAPE071124\FTIR R Software\EPCAPE FTIR Campaign\outputs0100625PM1SolAmmSub40'
AmmTable = readtable('peakareas-30.csv')

Conc_T_Rearrange.AmmAbs = AmmTable.ammScaling.*Conc_T_Rearrange.volume./13.8;

% x variables
X = [mean_ammonium, mean_chloride, mean_nitrate, mean_organics, mean_sulfate];
xNames = {'Ammonium', 'Chloride', 'Nitrate', 'Organics', 'Sulfate'};
y = Conc_T_Rearrange.AmmAbs;

% Create figure
figure('Position',[100 100 2000 400]); % wide figure for 5 subplots

for i = 1:5
    subplot(1,5,i)
    
    xi = X(:, i);
    
    % Keep only positive values
    valid = xi > 0 & y > 0;
    xi = xi(valid);
    yi = y(valid);
    
    % Scatter plot
    scatter(xi, yi, 50, 'b', 'filled'); hold on
    
    % Line of best fit (linear)
    p = polyfit(xi, yi, 1); % p(1)=slope, p(2)=intercept
    yfit = polyval(p, xi);
    plot(xi, yfit, 'r', 'LineWidth', 2)
    
    % Calculate r and p-value
    [r, pval] = corr(xi, yi, 'Rows', 'complete');
    
    % Display r, m, p in top left corner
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
title('Mt. Soledad','fontsize',16)


subplot(2,1,2)
hold on
%yyaxis left
plot(Conc_T_Rearrange_Sol.MatchDateTime',Conc_T_Rearrange_Sol.AmmAbs*6./Conc_T_Rearrange.volume);
%yyaxis right
plot(Conc_T_Rearrange_Sol.MatchDateTime',Conc_T_Rearrange_Sol.Amm);
legend('Ammonium Absorbance','NR Ammonium','box','off')
box on
grid on
title('Scripps Pier','fontsize',16)
%%
% Extract variables
x = Conc_T_Rearrange_Sol.Sulf;
y = Conc_T_Rearrange_Sol.AmmAbs;

% Remove NaN values
validIdx = ~isnan(x) & ~isnan(y);
x = x(validIdx);
y = y(validIdx);

% Create scatter plot
figure(25)
tiledlayout(1,2,'TileSpacing','tight','Padding','tight');
nexttile(1)
scatter(x, y, 50, 'MarkerFaceColor', [1 0 0], 'MarkerEdgeColor', 'none', ...
    'MarkerFaceAlpha', 0.3); % transparent red points
hold on;

% Fit line of best fit
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, 'r', 'LineWidth', 2); % solid red line

% Calculate correlation and p-value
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


% Labels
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
    'MarkerFaceAlpha', 0.3); % transparent red points
hold on;

% Fit line of best fit
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, 'r', 'LineWidth', 2); % solid red line

% Calculate correlation and p-value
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


% Labels
xlabel('Sulfate');
ylabel('Ammonium Abs');
box on;
grid on;

%Clearing the workspace
% 
clear
clc
%close all

%Pie charts
customColors = [255/255 0 255/255; 0 0 255/255; 255/255 128/255 0; 0 1 0; 0 128/255 128/255];

%%
%Get wavenumber
cd 'C:\PMF\100625PierAmmsub30v2'
wavenumber = table2array(readtable('variables.TXT'));

%%
%Getting factors
cd 'C:\PMF\100625PierAmmsub30v2\soln_094'
G_Table = readtable('G_FACTOR.TXT');
F_Table = readtable('F_FACTOR.TXT');
G_Array = table2array(G_Table);
F_Array = table2array(F_Table);
%%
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

sgtitle('Ammonium Subtracted Soledad <1.0 µm 4 Factor Solution'); % Set a global title for all subplots

figure('Position', [25, 25, 1800, 300]);
numRows = size(1,4); % Number of rows in F_Array
for i = 1:4
    subplot(1,4, i); % Create a subplot for each row
    plot(wavenumber, F_Array(i, :),'linewidth',2); % Plot the wavenumber against the current row of F_Array
    xlabel('Wavenumber');
    ylabel('Absorbance');
    title(['Factor ', num2str(i)]); % Title of each plot with row number
    set(gca, 'XDir', 'reverse'); % Reverse the direction of the x-axis
    grid on
    box on
end

sgtitle('Ammonium Subtracted Soledad <0.5 µm 4 Factor Solution'); % Set a global title for all subplots

%%
%Join FTIR and PMF
%cd 'D:\EPCAPE Week 100724\100924'
cd 'D:\EPCAPE Correlations'
%ConcT = readtable('EPCAPE_FTIR_Actual_Times_100824.csv');
%Conc_T = readtable('Conc_T_NoHydrates_100924.csv');
Conc_T = readtable('FTIRLibraryReuploadConc072924 - UCSDLibraryUploadBDL=0KeepUnidAlc1AcidSTDRep073024.csv');

cd 'C:\PMF\100625PierAmmsub30v2'
fid = fopen('samples.txt', 'r');
samplenames = textscan(fid, '%s', 'Delimiter', '\n');
samplenames = samplenames{1};

% Find the matching rows based on FilterName in samplenames
[isMatch, idx] = ismember(samplenames, Conc_T.FilterID);

% Keep only rows that have a match, and rearrange them according to samplenames
Conc_T_Rearrange = Conc_T(idx(isMatch), :);
Conc_T_Rearrange.G_Factor_1 = G_Array(:,1).*11.5;
Conc_T_Rearrange.G_Factor_2 = G_Array(:,2).*5.43;
Conc_T_Rearrange.G_Factor_3 = G_Array(:,3).*6.36;
Conc_T_Rearrange.G_Factor_4 = G_Array(:,4).*5.2; %UPDATED TO FOUR FACTOR PM1
%Conc_T_Rearrange.G_Factor_5 = G_Array(:,5).*4.51;

%%
%Join FTIR+PMF and XRF
cd 'D:\EPCAPE Correlations'
XRFT = readtable('XRF_data_Idealized_Start.csv');

% Assuming XRFT and PM1TFiltered are your tables
% and their datetime variables are DateTimeStartUTC and Start, respectively

% Convert datetime variables to a common name if necessary
XRFT.Properties.VariableNames{'DateTimeStartUTC'} = 'MatchDateTime';
Conc_T_Rearrange.Properties.VariableNames{'Start'} = 'MatchDateTime';

% Perform the inner join
JoinedTable = innerjoin(XRFT, Conc_T_Rearrange, 'Keys', 'MatchDateTime');
JoinedTableXRFConcTSoledad = JoinedTable(JoinedTable.Location == 1|JoinedTable.Location == 0,:);
%JoinedTableXRFConcTSoledad = JoinedTable; %CHANGE THIS
%%
% Normalize factor and plot
% Assuming G_Factor_sorted is your 318x4 array

% Normalize each row to the sum of its elements
rowSums = sum(G_Array, 2);
G_Factor_normalized = G_Array ./ rowSums * 100;

G_Factor_sorted2(:, 1) = G_Array(:, 1).*9.92;%FF1 %THESE ARE NONSENSE NUMBERS 07/14/25
G_Factor_sorted2(:, 2) = G_Array(:, 3).*5.25;%FF2
G_Factor_sorted2(:, 3) = G_Array(:, 2).*6.33;%Marine
G_Factor_sorted2(:, 4) = G_Array(:, 4).*5.25;%Biogenic
%G_Factor_sorted2(:, 5) = G_Array(:, 3).*5.56;%Biomass

Date = Conc_T_Rearrange.MatchDateTime;

G_Factor_mean = nanmean(G_Factor_sorted2);
PM1G_Factor_Mean = G_Factor_mean;

% % Step 1: Compute the mean of each column
% mean_row = mean(G_Factor_sorted2, 1);
% 
% % Step 2: Normalize the resulting row as percentages
% normalized_row = (mean_row / sum(mean_row)) * 100;

%%
%Join FTIR+PMF and SP2
cd 'D:\EPCAPE Correlations'
% SP2 rBC
load('SP2rBCAppended072224.mat')

rBC_time_dt = datetime(rBC_time, 'ConvertFrom', 'datenum');
rBC_mass(rBC_mass>1000) = NaN;
median_rBC_mass = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);

% Loop through each interval
for i = 1:length(Conc_T_Rearrange.MatchDateTime)
    % Find the indices of rBC_time_dt that fall within the current interval
    in_interval = rBC_time_dt >= Conc_T_Rearrange.MatchDateTime(i) & rBC_time_dt <= Conc_T_Rearrange.Stop(i);
    
    % Calculate the nanmean of rBC_mass for the current interval
    median_rBC_mass(i) = nanmedian(rBC_mass(in_interval));
end

%%
%Join FTIR+PMF and AMS
% AMS
load('ACSMJunkRemovedAmmoniumFixed10225.mat')
% Logical index for elements where incloud_class_AMS is not equal to 1
% valid_indices = incloud_class_AMS ~= 1;

% Apply the index to each array to keep only the valid data
% ammonium = ammonium(valid_indices);
% chloride = chloride(valid_indices);
% nitrate = nitrate(valid_indices);
% organics = organics(valid_indices);
% sulfate = sulfate(valid_indices);
% AMS_time = AMS_time(valid_indices);
% AMS_time_dt = datetime(AMS_time, 'ConvertFrom', 'datenum');

% Remove outliers using isoutlier (default is based on median)
ACSMNitrateJunkRemoved(isoutlier(ACSMNitrateJunkRemoved)) = NaN;
ACSMAmmoniumJunkRemoved2(isoutlier(ACSMAmmoniumJunkRemoved2)) = NaN;


% Initialize arrays to store the nanmeans for each interval
mean_ammonium = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
mean_chloride = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
mean_nitrate = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
mean_organics = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
mean_sulfate = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);

% Loop through each interval
for i = 1:length(Conc_T_Rearrange.MatchDateTime)
    % Find the indices of AMS_time_dt that fall within the current interval
    in_interval = ACSMTime >= Conc_T_Rearrange.MatchDateTime(i) & ACSMTime <= Conc_T_Rearrange.Stop(i);
    
    % Calculate the nanmean for each variable in the current interval
    mean_ammonium(i) = nanmean(ACSMAmmoniumJunkRemoved2(in_interval));
    mean_chloride(i) = nanmean(ACSMChlorideJunkRemoved(in_interval));
    mean_nitrate(i) = nanmean(ACSMNitrateJunkRemoved(in_interval));
    mean_organics(i) = nanmean(ACSMOrganicsJunkRemoved(in_interval));
    mean_sulfate(i) = nanmean(ACSMSulfateJunkRemoved(in_interval));
end


%%
%Join FTIR+PMF and AMS
% Meteorology
MetT = readtable('EPCAPEAppendedMeteorology072324.csv');
Met_Time = MetT.Time;
Wind_Speed = MetT.Wind_Speed_Average;
Air_Temp = MetT.Air_Temperature;
RH = MetT.Relative_Humidity;

% Initialize arrays to store the nanmeans for each interval
mean_Wind_Speed = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
mean_Air_Temp = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
mean_RH = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);

% Loop through each interval
for i = 1:length(Conc_T_Rearrange.MatchDateTime)
    % Find the indices of Met_Time that fall within the current interval
    in_interval = Met_Time >= Conc_T_Rearrange.MatchDateTime(i) & Met_Time <= Conc_T_Rearrange.Stop(i);
    
    % Calculate the nanmean for each variable in the current interval
    mean_Wind_Speed(i) = nanmean(Wind_Speed(in_interval));
    mean_Air_Temp(i) = nanmean(Air_Temp(in_interval));
    mean_RH(i) = nanmean(RH(in_interval));
end

% %%
% Join FTIR+PMF and Ozone
% cd 'D:\EPCAPE Correlations'
% 
% TOzone = readtable('Raw_CPC_Ozone_021423_021524_Flagged_100724.csv');
% OzoneTime = TOzone.Time;
% mean_ozone = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
% 
% % Loop through each interval
% for i = 1:length(Conc_T_Rearrange.MatchDateTime)
%     % Find the indices of AMS_time_dt that fall within the current interval
%     in_interval = OzoneTime >= Conc_T_Rearrange.MatchDateTime(i) & OzoneTime <= Conc_T_Rearrange.Stop(i);
%     
%     % Calculate the nanmean for each variable in the current interval
%     mean_ozone(i) = nanmedian(TOzone.Ozone_Concentration(in_interval));
% 
% end

%%
% Join FTIR+PMF and Radiation
cd 'D:\EPCAPE Correlations'

%TOzone = readtable('Raw_CPC_Ozone_021423_021524_Flagged_100724.csv');
load('EPCSKYRAD100824.mat')
mean_shortdn = zeros(length(Conc_T_Rearrange.MatchDateTime), 1);
skyrad_time = datetime(skyrad_time, 'TimeZone', '');
% Loop through each interval
for i = 1:length(Conc_T_Rearrange.MatchDateTime)
    % Find the indices of AMS_time_dt that fall within the current interval
    in_interval = skyrad_time >= Conc_T_Rearrange.MatchDateTime(i) & skyrad_time <= Conc_T_Rearrange.Stop(i);
    
    % Calculate the nanmean for each variable in the current interval
    mean_shortdn(i) = nanmean(dnshort(in_interval));

end

%%
% Join FTIR+PMF and ARMTRAJ
cd 'D:\EPCAPE Correlations'

TTraj = readtable('EPCAPE_trajectory_cluster_UTC_updated.csv');

Start = Conc_T_Rearrange.MatchDateTime;
Stop = Conc_T_Rearrange.Stop;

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

Conc_T1 = Conc_T_Rearrange(ARMTRAJ58 == 1, :);
Conc_T2 = Conc_T_Rearrange(ARMTRAJ58 == 2, :);
Conc_T3 = Conc_T_Rearrange(ARMTRAJ58 == 3, :);
Conc_T4 = Conc_T_Rearrange(ARMTRAJ58 == 4, :);
Conc_T5 = Conc_T_Rearrange(ARMTRAJ58 == 5, :);

array_48_52 = Conc_T1{:, 46:49};
% Calculate the mean of each column
mean_array = mean(array_48_52, 'omitnan');  % 'omitnan' ignores NaN values
mean_array_percent = (mean_array / sum(mean_array)) * 100;

arrayappended = [mean_array_percent];

array_48_52 = Conc_T2{:, 46:49};
% Calculate the mean of each column
mean_array = mean(array_48_52, 'omitnan');  % 'omitnan' ignores NaN values
mean_array_percent = (mean_array / sum(mean_array)) * 100;

arrayappended = [arrayappended;mean_array_percent];

array_48_52 = Conc_T3{:, 46:49};
% Calculate the mean of each column
mean_array = mean(array_48_52, 'omitnan');  % 'omitnan' ignores NaN values
mean_array_percent = (mean_array / sum(mean_array)) * 100;

arrayappended = [arrayappended;mean_array_percent];

array_48_52 = Conc_T4{:, 46:49};
% Calculate the mean of each column
mean_array = mean(array_48_52, 'omitnan');  % 'omitnan' ignores NaN values
mean_array_percent = (mean_array / sum(mean_array)) * 100;

arrayappended = [arrayappended;mean_array_percent];

array_48_52 = Conc_T5{:, 46:49};
% Calculate the mean of each column
mean_array = mean(array_48_52, 'omitnan');  % 'omitnan' ignores NaN values
mean_array_percent = (mean_array / sum(mean_array)) * 100;

arrayappended = [arrayappended;mean_array_percent];
arrayappendedcheck = arrayappended(:, [1, 4, 2, 3, 5:end]);

%Factor 1 is FF1
%Factor 4 is FF2
%Factor 2 is marine
%Factor 3 is BB
%Factor 5 is biogenic

%
figure()
bar(arrayappendedcheck, 'stacked','barwidth',1);
%xlabel('Month','fontsize',16);
ylabel('Normalized Factor Strength (%)','fontsize',16);
title('PMF % By ARMTRAJSFC FT','fontsize',16);
legend('SC', 'FF', 'Salton Sea', 'Biomass Burning','Biogenic', 'Location', 'northoutside', 'Orientation', 'horizontal','fontsize',16);
xticks(1:12);
xticklabels({'Coastal-NW' 'LA-LB' 'Southerly' 'Easterly' 'Westerly'});
ylim([0 100])
xlim([0.5 5.5])
set(gca, 'FontSize', 14);  % Adjust font size as needed

%%
% ARMTRAJ extra code
cd 'D:\EPCAPE Correlations'

TTraj = readtable('EPCAPE_trajectory_cluster_UTC_updated.csv');
Start = Conc_T_Rearrange.MatchDateTime;
Stop = Conc_T_Rearrange.Stop;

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

Conc_T1 = Conc_T_Rearrange(ARMTRAJ58 == 1, :);
Conc_T2 = Conc_T_Rearrange(ARMTRAJ58 == 2, :);
Conc_T3 = Conc_T_Rearrange(ARMTRAJ58 == 3, :);
Conc_T4 = Conc_T_Rearrange(ARMTRAJ58 == 4, :);
Conc_T5 = Conc_T_Rearrange(ARMTRAJ58 == 5, :);
Conc_T6 = Conc_T_Rearrange;

%%
cd 'D:\EPCAPE071124\FTIR R Software\EPCAPE FTIR Campaign\outputs0100625PM1SolAmmSub40\Pier'
AmmTable = readtable('peakareas-30.csv')

Conc_T_Rearrange.AmmAbs = AmmTable.ammScaling;

% x variables
X = [mean_ammonium, mean_chloride, mean_nitrate, mean_organics, mean_sulfate];
xNames = {'Ammonium', 'Chloride', 'Nitrate', 'Organics', 'Sulfate'};
y = Conc_T_Rearrange.AmmAbs;

% Create figure
figure('Position',[100 100 2000 400]); % wide figure for 5 subplots

for i = 1:5
    subplot(1,5,i)
    
    xi = X(:, i);
    
    % Keep only positive values
    valid = xi > 0.044 & y > 0;
    xi = xi(valid);
    yi = y(valid);
    
    % Scatter plot
    scatter(xi, yi, 50, 'b', 'filled'); hold on
    
    % Line of best fit (linear)
    p = polyfit(xi, yi, 1); % p(1)=slope, p(2)=intercept
    yfit = polyval(p, xi);
    plot(xi, yfit, 'r', 'LineWidth', 2)
    
    % Calculate r and p-value
    [r, pval] = corr(xi, yi, 'Rows', 'complete');
    
    % Display r, m, p in top left corner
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

% x variables
X = [mean_ammonium, mean_chloride, mean_nitrate, mean_organics, mean_sulfate];
xNames = {'Ammonium', 'Chloride', 'Nitrate', 'Organics', 'Sulfate'};
y = Conc_T_Rearrange.AmmAbs;

% Create figure
figure('Position',[100 100 2000 400]); % wide figure for 5 subplots

for i = 1:5
    subplot(1,5,i)
    
    xi = X(:, i);
    
    % Keep only positive values
    valid = xi > 0 & y > 0;
    xi = xi(valid);
    yi = y(valid);
    
    % Scatter plot
    scatter(xi, yi, 50, 'b', 'filled'); hold on
    
    % Line of best fit (linear)
    p = polyfit(xi, yi, 1); % p(1)=slope, p(2)=intercept
    yfit = polyval(p, xi);
    plot(xi, yfit, 'r', 'LineWidth', 2)
    
    % Calculate r and p-value
    [r, pval] = corr(xi, yi, 'Rows', 'complete');
    
    % Display r, m, p in top left corner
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
%yyaxis left
plot(Conc_T_Rearrange_Sol.MatchDateTime',Conc_T_Rearrange_Sol.AmmAbs*6./Conc_T_Rearrange.volume);
%yyaxis right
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
%yyaxis left
plot(Conc_T_Rearrange_Sol.MatchDateTime',Conc_T_Rearrange_Sol.AmmAbs*6./Conc_T_Rearrange.volume);
%yyaxis right
plot(Conc_T_Rearrange_Sol.MatchDateTime',Conc_T_Rearrange_Sol.Amm);
legend('Ammonium Absorbance','NR Ammonium','box','off')
box on
grid on
title('Scripps Pier','fontsize',16)
subplot(2,1,2)
plot(Conc_T_Rearrange_Sol.MatchDateTime',Conc_T_Rearrange_Sol.Sulf);
legend('NR Sulfate','box','off')
%%
% Extract variables
x = Conc_T_Rearrange_Sol.Sulf;
y = Conc_T_Rearrange_Sol.AmmAbs;

% Remove NaN values
validIdx = ~isnan(x) & ~isnan(y);
x = x(validIdx);
y = y(validIdx);

% Create scatter plot
figure(25)
nexttile(1)
scatter(x, y, 50, 'MarkerFaceColor', [0 0 1], 'MarkerEdgeColor', 'none', ...
    'MarkerFaceAlpha', 0.3); % transparent red points
hold on;

% Fit line of best fit
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, 'b', 'LineWidth', 2); % solid red line

% Calculate correlation and p-value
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


% Labels
xlabel('NR Sulfate (µg/m^3)','fontsize',16);
ylabel('NV Ammonium','fontsize',16);
box on;
grid on;


x = mean_nitrate;
y = mean_ammonium;

% Remove NaN values
validIdx = ~isnan(x) & ~isnan(y);
x = x(validIdx);
y = y(validIdx);

% Create scatter plot
nexttile(2)
scatter(x, y, 50, 'MarkerFaceColor', [0 0 1], 'MarkerEdgeColor', 'none', ...
    'MarkerFaceAlpha', 0.3); % transparent red points
hold on;

% Fit line of best fit
p = polyfit(x, y, 1);
yfit = polyval(p, x);
plot(x, yfit, 'b', 'LineWidth', 2); % solid red line

% Calculate correlation and p-value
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


% Labels
xlabel('NR Nitrate (µg/m^3)','fontsize',16);
ylabel('NR Ammonium (µg/m^3)','fontsize',16);
box on;
grid on;

%%
nexttile(2)
ylim([0 2.5])