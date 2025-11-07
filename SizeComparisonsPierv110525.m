%Author: Christian Pelayo
%Affiliation: Scripps Institution of Oceanography
%Purpose: Creates size distribution plot at Pier
%Makes Figure 5b
%Date Last Edited: 11/05/25
 
% Clear workspace
clc
close all

% Read in FTIR data and filter table
cd 'D:\EPCAPE Correlations'
T_Conc = readtable('UCSDLibraryFTIRv102125 - -30highlow.csv');
x3OFG       = T_Conc.x3OFG == 1;
noMaintenance = T_Conc.MaintenanceFlag == 0;
filterMask   = T_Conc.FilterMask == 4;
volumeMin       = T_Conc.volume > 3;
combinedCondition = x3OFG & noMaintenance & filterMask & volumeMin;
T_Conc = T_Conc(combinedCondition, :);

% Read in ACSM data and add to table
load('ACSMJunkRemovedAmmoniumFixed10225.mat')
meanOrganics = nan(height(T_Conc),1);
for i = 1:height(T_Conc)
    inRange = ACSMTime >= T_Conc.Start(i) & ACSMTime <= T_Conc.Stop(i);
    meanOrganics(i) = nanmean(ACSMOrganicsJunkRemoved(inRange));
end
T_Conc.MeanACSMOrganics = meanOrganics;
nanPierOrg = nanmean(T_Conc.MeanACSMOrganics)

load('AMSJunkedRemoved091724.mat')
meanOrganics = nan(height(T_Conc),1);
for i = 1:height(T_Conc)
    inRange = AMSTime >= T_Conc.Start(i) & AMSTime <= T_Conc.Stop(i);
    meanOrganics(i) = nanmean(AMSOrganicsMeanCVI(inRange));
end
T_Conc.MeanACSMOrganics = meanOrganics;
nanPierOrg = nanmean(T_Conc.MeanACSMOrganics)

% Read in SMPS+APS data and add to table
load('EPCAPE_Pier_PNSD_kmeans_Osawa_v20250724vPMSD.mat')
numIntervals = height(T_Conc);
PMSD_cell = cell(numIntervals, 1);  
PMSD_mean_cell = cell(numIntervals, 1); 
for i = 1:numIntervals
    inRange = EPCAPE_time_5min >= T_Conc.Start(i) & EPCAPE_time_5min <= T_Conc.Stop(i);
    PMSD_cell{i} = EPCAPE_Pier_PMSD_merged_5min(:, inRange);
    PMSD_mean_cell{i} = mean(PMSD_cell{i}, 2, 'omitnan'); 
end

% Calculate mass concentration in bins
PMSD_matrix = cell2mat(PMSD_mean_cell');
PMSD_overall_mean = mean(PMSD_matrix, 2, 'omitnan');  
disp(PMSD_overall_mean);
PMSDStdTrace = std(PMSD_matrix, 0, 2, 'omitnan'); 
disp(PMSDStdTrace);
PMSD_subset = PMSD_overall_mean(1:67);
D_subset = D_merged(1:67);
dlogDp_subset = diff(log10(D_subset));
dlogDp_subset = [dlogDp_subset; dlogDp_subset(end)]; 
totalMass_subset = sum(PMSD_subset .* dlogDp_subset);
disp(totalMass_subset);

%% Figure 5b
figure('Position', [100 100 750 600]);
hold on;
varOrder = {'Alcohol_Sum_', 'Alkane', 'Acid_Sum_', 'Amine', 'Carbonyl'};
customColors = [255/255 0 255/255;      
                0 0 255/255;            
                0 1 0;                  
                255/255 128/255 0;      
                0 128/255 128/255];     
meanValues = nanmean(T_Conc{:, varOrder}, 1); 
Dp_min = 0.05;
Dp_max = 1;
deltaLogDp = log10(Dp_max) - log10(Dp_min);
dMdlogDpValues = meanValues ./ deltaLogDp;  
barWidth = 1;               
barCenter = 0.5*(Dp_min+Dp_max);  
h = bar(barCenter, dMdlogDpValues, barWidth, 'stacked');
for k = 1:length(h)
    h(k).FaceColor = customColors(k,:);
end
upper = PMSD_overall_mean + PMSDStdTrace;
lower = PMSD_overall_mean - PMSDStdTrace;
fill([D_merged; flipud(D_merged)], [lower; flipud(upper)], ...
     [0.5 0.5 0.5], 'FaceAlpha', 0.3, 'EdgeColor', 'none');
plot(D_merged, PMSD_overall_mean, 'k-', 'LineWidth', 2);
rectangle('Position',[Dp_min, 0, Dp_max-Dp_min, 1.746], ...
          'EdgeColor','k', 'LineStyle','--','LineWidth',1.5, 'FaceColor','none');
rectangle('Position',[Dp_min, 0, Dp_max-Dp_min, 2.2926], ...
          'EdgeColor','k', 'LineStyle','-.','LineWidth',1.5, 'FaceColor','none');
OMsum_std = std(T_Conc.OMsum);
hold on;
errorbar(0.25, sum(dMdlogDpValues), OMsum_std, 'k', 'LineWidth', 2, 'CapSize', 10);
h_solid = plot(nan, nan, 'k-', 'LineWidth', 1.5); 
h_dash  = plot(nan, nan, 'k--', 'LineWidth', 1.5); 
h_dotted  = plot(nan, nan, 'k-.', 'LineWidth', 1.5);
legend([h_solid, h_dotted, h_dash], {'SMPS+APS', 'PM','NR OM'}, 'Location', 'northwest', ...
       'FontSize', 16, 'Box', 'off');
xlabel('Particle Diameter (µm)','fontsize',16);
xlim([0.05 1]);
ylim([0 14]);  
set(gca,'XScale','log');
box on
xticks([0.00 1]);
xticklabels({'0.00','1'});
text(0.5, 0.90, 'b)', 'Units', 'normalized', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 16, 'FontWeight', 'bold');
yticklabels('')
