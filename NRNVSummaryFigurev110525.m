%Author: Christian Pelayo
%Affiliation: Scripps Institution of Oceanography
%Purpose: Makes Figure 8, NR-NV correlations to NR and NV PMF factors and
%NR species and their mass concentrations
%Makes Figure 8
%Date Last Edited: 11/05/25

% Clear workspace
clear
clc
close all

% Read in bar labels, R-values, and mass concentrations of NR species and
% PMF and NV PMF
labels = {'NR C-OOA','NR MO-OOA','NR LV-OOA','NV BB','NV BB','NA','NR HOA','NR HOA','NA', ...
          'NR Nitrate','NR Nitrate','NR Ammonium','NR Ammonium','NA','NR Sulfate','NR Sulfate','NA', ...
          'NR LO-OOA','NR SV-OOA','NV FF','NV FF','NA','NV SC','NV SC','NR SR-OOA','NR MSA','NA','NV DC','NV DC'};

values_bottom = [0.77 0.74 0.8 0.45 0.19 NaN 0.33 0.69 NaN 0.68 0.67 0.53 0.46 NaN ...
                 0.34 0.35 NaN 0.24 0.82 0.13 -0.12 NaN -0.01 -0.09 -0.03 0.7 NaN -0.13 -0.16];

values_top = [0.51 0.39 0.95 0.25 0.23 NaN 0.10 0.22 NaN 0.29 0.23 0.35 0.55 NaN ...
              0.84 0.75 NaN 0.19 0.45 0.28 0.19 NaN 0.46 0.38 0.10 0.28 NaN 0.19 0.14];
grey = [0.85 0.85 0.85];
colors = {
    [159 209 175]/255, [112 157 196]/255, grey, [0.5 0 0.13], [0.5 0 0.13], ...
    grey, [254 216 116]/255, [254 216 116]/255, grey, [0 0 1], [0 0 1], [1 1 0], [1 1 0], ...
    grey, [1 0 0], [1 0 0], grey, [196 112 170]/255, grey, [0 0 0.5], [0 0 0.5], ...
    grey, [0 0.75 1], [0 0.75 1], [125 112 196]/255, grey, grey, [1 0.08 0.58], [1 0.08 0.58]
    };

highlightBars = [3, 5, 8, 11, 13, 16, 19, 21, 24, 26, 29]; 

figure('Color','w','Position',[100 100 1400 800]);
tiledlayout(2,1,'TileSpacing','tight','Padding','compact');
barPositions = 1:length(values_bottom);

% Plot NR-NV on bottom
nexttile(2)
hold on
for i = 1:length(values_bottom)
    if ~isnan(values_bottom(i))
        bar(barPositions(i), values_bottom(i), 'FaceColor', colors{i}, ...
            'EdgeColor','k', 'LineWidth', 0.5, 'BarWidth', 1);
    end
end

for i = highlightBars
    if i <= numel(values_bottom) && ~isnan(values_bottom(i))
        yVal = values_bottom(i);
        if yVal >= 0
            yLines = 0.05:0.05:yVal;
        else
            yLines = 0.05:-0.05:yVal;
        end
        for y = yLines
            line([i-0.5 i+0.5], [y y], 'Color','w', 'LineWidth',1.5);
        end
    end
end

xticks = []; xticklabels_final = {};
i = 1;
while i <= length(labels)
    if strcmp(labels{i}, 'NA')
        i = i + 1; continue
    end
    j = i;
    while j+1 <= length(labels) && strcmp(labels{i}, labels{j+1})
        j = j + 1;
    end
    xticks = [xticks, (i+j)/2];
    xticklabels_final = [xticklabels_final, labels{i}];
    i = j + 1;
end

set(gca, 'XTick', xticks, 'XTickLabel', xticklabels_final, 'XTickLabelRotation', 45)
ylabel('NR–NV R-value','FontSize',16)
set(gca, 'FontSize', 12, 'Box', 'off')
ylim([-0.2 1])
xlim([0 length(values_bottom)+1])
box on

% Plot mass concentration of NR and NV factors and NR species
nexttile(1)
hold on
for i = 1:length(values_top)
    if ~isnan(values_top(i))
        bar(barPositions(i), values_top(i), 'FaceColor', colors{i}, ...
            'EdgeColor','k', 'LineWidth', 0.5, 'BarWidth', 1);
    end
end

for i = highlightBars
    if i <= numel(values_top) && ~isnan(values_top(i))
        yVal = values_top(i);
        if yVal >= 0
            yLines = 0.05:0.05:yVal;
        else
            yLines = 0.05:-0.05:yVal;
        end
        for y = yLines
            line([i-0.5 i+0.5], [y y], 'Color','w', 'LineWidth',1.5);
        end
    end
end

xticks = []; xticklabels_final = {};
i = 1;
while i <= length(labels)
    if strcmp(labels{i}, 'NA')
        i = i + 1; continue
    end
    j = i;
    while j+1 <= length(labels) && strcmp(labels{i}, labels{j+1})
        j = j + 1;
    end
    xticks = [xticks, (i+j)/2];
    xticklabels_final = [xticklabels_final, labels{i}];
    i = j + 1;
end

set(gca, 'XTick', xticks, 'XTickLabel', xticklabels_final, 'XTickLabelRotation', 45)
ylabel('Mass Concentration (µg/m³)','FontSize',16)
set(gca, 'FontSize', 12, 'Box', 'off')
ylim([0 1])
xlim([0 length(values_top)+1])
box on
xticklabels('')
