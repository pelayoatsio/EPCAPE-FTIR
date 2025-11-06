%Author: Christian Pelayo
%Affiliation: Scripps Institution of Oceanography
%Purpose: Creates size distribution plot at Pier
%Makes Figure 5b
%Date Last Edited: 11/05/25
 
%clear
clc
close all

% Filter data
cd 'D:\EPCAPE Correlations'
%T_Conc = readtable('FTIRLibraryReuploadConc072924 - UCSDLibraryUploadBDL=0KeepUnidAlc1AcidSTDRep073024.csv');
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
% --- Plot shaded gray band FIRST, behind bars ---
upper = PMSD_overall_mean + PMSDStdTrace;
lower = PMSD_overall_mean - PMSDStdTrace;

fill([D_merged; flipud(D_merged)], [lower; flipud(upper)], ...
     [0.5 0.5 0.5], 'FaceAlpha', 0.3, 'EdgeColor', 'none');

plot(D_merged, PMSD_overall_mean, 'k-', 'LineWidth', 2);

% Step 4: Optional: overlay a rectangle showing the bin
rectangle('Position',[Dp_min, 0, Dp_max-Dp_min, 1.746], ...
          'EdgeColor','k', 'LineStyle','--','LineWidth',1.5, 'FaceColor','none');


% Step 4: Optional: overlay a rectangle showing the bin
rectangle('Position',[Dp_min, 0, Dp_max-Dp_min, 2.2926], ...
          'EdgeColor','k', 'LineStyle','-.','LineWidth',1.5, 'FaceColor','none');

% Compute standard deviation of OMsum in mass concentration
OMsum_std = std(T_Conc.OMsum);

% Plot error bar on top of stacked bar
hold on;
errorbar(0.25, sum(dMdlogDpValues), OMsum_std, 'k', 'LineWidth', 2, 'CapSize', 10);

% Create dummy lines for legend
h_solid = plot(nan, nan, 'k-', 'LineWidth', 1.5);   % solid black line
h_dash  = plot(nan, nan, 'k--', 'LineWidth', 1.5); % dashed black line
h_dotted  = plot(nan, nan, 'k-.', 'LineWidth', 1.5); % dashed black line

% Add legend
legend([h_solid, h_dotted, h_dash], {'SMPS+APS', 'PM','NR OM'}, 'Location', 'northwest', ...
       'FontSize', 16, 'Box', 'off');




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
%load('AMSJunkedRemoved091724.mat')
load('ACSMJunkRemovedAmmoniumFixed10225.mat')

% Preallocate array for mean values
meanOrganics = nan(height(T_Conc),1);

for i = 1:height(T_Conc)
    % Logical index for ACSMTime between Start and Stop
    inRange = ACSMTime >= T_Conc.Start(i) & ACSMTime <= T_Conc.Stop(i);
    
    % Calculate nanmean of ACSMOrganicsJunkRemoved in that range
    meanOrganics(i) = nanmean(ACSMOrganicsJunkRemoved(inRange));
end

% Add as new column to table
T_Conc.MeanACSMOrganics = meanOrganics;
nanPierOrg = nanmean(T_Conc.MeanACSMOrganics)

%%
load('AMSJunkedRemoved091724.mat')
%load('ACSMJunkRemovedAmmoniumFixed10225.mat')

% Preallocate array for mean values
meanOrganics = nan(height(T_Conc),1);

for i = 1:height(T_Conc)
    % Logical index for ACSMTime between Start and Stop
    inRange = AMSTime >= T_Conc.Start(i) & AMSTime <= T_Conc.Stop(i);
    
    % Calculate nanmean of ACSMOrganicsJunkRemoved in that range
    meanOrganics(i) = nanmean(AMSOrganicsMeanCVI(inRange));
end

% Add as new column to table
T_Conc.MeanACSMOrganics = meanOrganics;
nanPierOrg = nanmean(T_Conc.MeanACSMOrganics)
%%
load('EPCAPE_Pier_PNSD_kmeans_Osawa_v20250724vPMSD.mat')

% Preallocate cell arrays
numIntervals = height(T_Conc);
PMSD_cell = cell(numIntervals, 1);       % raw data
PMSD_mean_cell = cell(numIntervals, 1);  % mean across rows

for i = 1:numIntervals
    % Logical index for times within the start-stop interval
    inRange = EPCAPE_time_5min >= T_Conc.Start(i) & EPCAPE_time_5min <= T_Conc.Stop(i);
    
    % Extract corresponding columns from EPCAPE_Pier_PMSD_merged_5min
    PMSD_cell{i} = EPCAPE_Pier_PMSD_merged_5min(:, inRange);
    
    % Calculate mean across rows (1st dimension) and store
    PMSD_mean_cell{i} = mean(PMSD_cell{i}, 2, 'omitnan');  % 1xN_i
end


% Convert the cell array to a 100x294 matrix
PMSD_matrix = cell2mat(PMSD_mean_cell');  % transpose so dimensions align
% Now PMSD_matrix is 100 x 294

% Take the mean across the 2nd dimension (across the 294 cells)
PMSD_overall_mean = mean(PMSD_matrix, 2, 'omitnan');  % 100x1

% Display result
disp(PMSD_overall_mean);

% Calculate row-wise standard deviation, ignoring NaNs
PMSDStdTrace = std(PMSD_matrix, 0, 2, 'omitnan');  % 100×1

% Display result
disp(PMSDStdTrace);

%%
% Calculate log bin widths
% Select the first 67 bins
PMSD_subset = PMSD_overall_mean(1:67);
D_subset = D_merged(1:67);

% Calculate log bin widths for these bins
dlogDp_subset = diff(log10(D_subset));
dlogDp_subset = [dlogDp_subset; dlogDp_subset(end)];  % extend to match 67×1

% Total mass concentration for bins 1-67
totalMass_subset = sum(PMSD_subset .* dlogDp_subset);

disp(totalMass_subset);
