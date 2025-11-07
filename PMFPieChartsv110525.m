%Author: Christian Pelayo
%Affiliation: Scripps Institution of Oceanography
%Purpose: Reads in and plots PMF solution composition
%Makes Figure 3 mass fractions and provides data for Table S6
%Date Last Edited: 11/05/25

% Clear workspace
clear
clc
close all

% Read in PMF composition
cd 'D:\EPCAPE Correlations'
T = readtable('FINALSOLUTION - FixedFF2.csv');
conc = [T.Alcohol_Sum_ T.Alkane T.Amine T.Acid_Sum_ T.Carbonyl];

% OFG color scheme
customColors = [255/255 0 255/255; 0 0 255/255; 255/255 128/255 0; 0 1 0; 0 128/255 128/255];

%% Figure 3 and Table S6
figure('Position',[25 25 1800 900])
t = tiledlayout(4, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
rowsToPlot = [1 1 2 2 3 3 4 4 5 6 7 8 9 10 11 12];

for i = 1:length(rowsToPlot)
    rowIdx = rowsToPlot(i);  
    conctemp = conc(rowIdx, :); 
    PM1_Row_Sum = nansum(conctemp);
    PM1_Mass_Fraction_Normalized = (conctemp ./ PM1_Row_Sum) * 100;

    ax = nexttile;
    h = pie(PM1_Mass_Fraction_Normalized);
    colormap(ax, customColors);
    textObjs = findobj(h, 'Type', 'text'); 
    for k = 1:length(textObjs)
        val = PM1_Mass_Fraction_Normalized(k);
        textObjs(k).String = sprintf('%.2f%%', val);
    end
end