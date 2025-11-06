%Author: Christian Pelayo
%Affiliation: Scripps Institution of Oceanography
%Purpose: Plots time series of NV OFGs at all sites and sizes
%Makes Figure S1
%Date Last Edited: 11/05/25

%Clear workspace
clear
clc
close all

%Load in FTIR data then separate by site and size and filter
cd 'D:\EPCAPE Correlations'

T_Conc = readtable('FTIRLibraryReuploadConc072924 - UCSDLibraryUploadBDL=0KeepUnidAlc1AcidSTDRep073024.csv');
T_Conc = readtable('UCSDLibraryFTIRv102125 - -30highlow.csv');

condition1 = T_Conc.x3OFG == 1;
condition2 = T_Conc.Alkane > 0;
condition3 = T_Conc.MaintenanceFlag == 0;
condition4 = T_Conc.FilterMask == 1;
condition5 = T_Conc.volume > 3;

combinedCondition = condition1 & condition3 & condition4 & condition5;
T_Sol = T_Conc(combinedCondition, :);

condition1 = T_Conc.x3OFG == 1;
condition2 = T_Conc.Alkane > 0;
condition3 = T_Conc.MaintenanceFlag == 0;
condition4 = T_Conc.FilterMask == 4;
condition5 = T_Conc.volume > 3;

combinedCondition = condition1 & condition3 & condition4 & condition5;
T_Pier = T_Conc(combinedCondition, :);

condition1 = T_Conc.x3OFG == 1;
condition2 = T_Conc.Alkane > 0;
condition3 = T_Conc.MaintenanceFlag == 0;
condition4 = T_Conc.FilterMask == 3;
condition5 = T_Conc.volume > 3;

combinedCondition = condition1 & condition3 & condition4 & condition5;
T_B05 = T_Conc(combinedCondition, :);

condition1 = T_Conc.x3OFG == 1;
condition2 = T_Conc.Alkane > 0;
condition3 = T_Conc.MaintenanceFlag == 0;
condition4 = T_Conc.FilterMask == 3;
condition5 = T_Conc.volume > 3;

combinedCondition = condition1 & condition3 & condition4 & condition5;
T_B18 = T_Conc(combinedCondition, :);

varNames = {'Alcohol_Sum_', 'Alkane', 'Amine', 'Acid_Sum_', 'Carbonyl'};
customColors = [255/255 0 255/255;
                0 0 255/255;
                255/255 128/255 0;
                0 1 0;
                0 128/255 128/255];

T_Sol = sortrows(T_Sol, 'Start');
x = T_Sol.Start;
y = T_Sol{:, varNames};

%Plot data
figure('Position',[25 25 900 1000])
tiledlayout(4,1,'TileSpacing','compact','Padding','compact');
nexttile(2)
b = bar(x, y, 'stacked', 'EdgeColor', 'none','barwidth',1);
hold on;
ylim([0 5])
for i = 1:numel(varNames)
    b(i).FaceColor = customColors(i, :);
end
box on;
xlim([datetime(2023,2,13) datetime(2024,2,15)]);
xticklabels('')
text(0.02, 0.95, 'Mt. Soledad <1 µm', 'Units', 'normalized', ...
    'FontSize', 16, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');

varNames = {'Alcohol_Sum_', 'Alkane', 'Amine', 'Acid_Sum_', 'Carbonyl'};
customColors = [255/255 0 255/255;
                0 0 255/255;
                255/255 128/255 0;
                0 1 0;
                0 128/255 128/255];

T_Pier = sortrows(T_Pier, 'Start');
x = T_Pier.Start;
y = T_Pier{:, varNames};

nexttile(1)
b = bar(x, y, 'stacked', 'EdgeColor', 'none','barwidth',1);
hold on;
ylim([0 5])
for i = 1:numel(varNames)
    b(i).FaceColor = customColors(i, :);
end
box on;
xlim([datetime(2023,2,13) datetime(2024,2,15)]);
xticklabels('')
text(0.02, 0.95, 'Scripps Pier <1 µm', 'Units', 'normalized', ...
    'FontSize', 16, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');

varNames = {'Alcohol_Sum_', 'Alkane', 'Amine', 'Acid_Sum_', 'Carbonyl'};
customColors = [255/255 0 255/255;
                0 0 255/255;
                255/255 128/255 0;
                0 1 0;
                0 128/255 128/255];

T_B05 = sortrows(T_B05, 'Start');
x = T_B05.Start;
y = T_B05{:, varNames};

nexttile(3)
b = bar(x, y, 'stacked', 'EdgeColor', 'none','barwidth',1);
hold on;
ylim([0 5])
for i = 1:numel(varNames)
    b(i).FaceColor = customColors(i, :);
end
box on;
xlim([datetime(2023,2,13) datetime(2024,2,15)]);
xticklabels('')
ylabel('                             Mass Concentration (µg/m^3)','fontsize',16)
text(0.02, 0.95, 'Mt. Soledad <0.5 µm', 'Units', 'normalized', ...
    'FontSize', 12, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');

varNames = {'Alcohol_Sum_', 'Alkane', 'Amine', 'Acid_Sum_', 'Carbonyl'};
customColors = [255/255 0 255/255;
                0 0 255/255;
                255/255 128/255 0;
                0 1 0;
                0 128/255 128/255];

T_B18 = sortrows(T_B18, 'Start');
x = T_B18.Start;
y = T_B18{:, varNames};

nexttile(4)
b = bar(x, y, 'stacked', 'EdgeColor', 'none','barwidth',1);
hold on;
ylim([0 5])
for i = 1:numel(varNames)
    b(i).FaceColor = customColors(i, :);
end
legend('Alcohol','Alkane','Amine','Acid','Carbonyl','Location', 'northeast','fontsize',12,'box','off');
box on;
xlim([datetime(2023,2,13) datetime(2024,2,15)]);
text(0.02, 0.95, 'Mt. Soledad <0.18 µm', 'Units', 'normalized', ...
    'FontSize', 16, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
