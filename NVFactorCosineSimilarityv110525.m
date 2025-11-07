%Author: Christian Pelayo
%Affiliation: Scripps Institution of Oceanography
%Purpose: Makes heat map of cosine similarity of PMF factors to literature
%Date Last Edited: 11/05/25
 
% Clear workspace
clear
clc
close all

% Generate labels
studies = {
    'Hawkins 2010a Combustion'
    'Hawkins 2010a Marine'
    'Hawkins 2010b Fossil Fuel Combustion'
    'Hawkins 2010b Polluted Marine'
    'Hawkins 2010b Biomass Burning'
    'Schwartz 2010 Combustion'
    'Schwartz 2010 Biogenic'
    'Shaw 2010 Mixed Combustion'
    'Shaw 2010 Ocean Derived'
    'Frossard 2011 ICEALOT Combustion'
    'Frossard 2011 ICEALOT Marine'
    'Takahama 2011 Combustion'
    'Takahama 2011 Biomass Burning'
    'Takahama 2011 Biogenic'
    'Corrigan 2013 Fossil Fuel 1'
    'Corrigan 2013 Fossil Fuel 2'
    'Corrigan 2013 Biomass Burning'
    'Corrigan 2013 Biogenic'
    'Takahama 2013 FF1'
    'Takahama 2013 FF2'
    'Takahama 2013 Marine'
    'Takahama 2013 BB'
    'Kuzmiakova 2017 Processed 1'
    'Kuzmiakova 2017 Processed 2'
    'Kuzmiakova 2017 Hydroxyl'
    'Kuzmiakova 2017 Hydrocarbon'
    'Chen 2018 Fontana FFC'
    'Chen 2018 Fontana MC'
    'Chen 2018 Fontana DDS'
    'Chen 2018 Fresno BB'
    'Liu 2018 FFC'
    'Liu 2018 MS'
    'Xia 2022 Aged FFC'
    'Xia 2022 Vegetative Detritus'
    'Xia 2022 BB'
};
factors = {
    'SC_M_t_._S_o_l_e_d_a_d'
    'SC_S_c_r_i_p_p_s_ _P_i_e_r'
    'FF_M_t_._S_o_l_e_d_a_d'
    'FF_S_c_r_i_p_p_s_ _P_i_e_r'
    'DC_M_t_._S_o_l_e_d_a_d'
    'DC_S_c_r_i_p_p_s_ _P_i_e_r'
    'BB_M_t_._S_o_l_e_d_a_d'
    'BB_S_c_r_i_p_p_s_ _P_i_e_r'
};

% Generate cosine similarity matrix
data = [
0.78 0.82 0.66 0.56 0.22 0.27 0.13 0.23
0.59 0.60 0.44 0.36 0.73 0.77 0.22 0.27
0.83 0.87 0.73 0.64 0.20 0.24 0.12 0.22
0.81 0.84 0.74 0.66 0.40 0.44 0.18 0.27
0.88 0.80 0.73 0.69 0.15 0.22 0.75 0.83
0.74 0.78 0.62 0.53 0.32 0.37 0.12 0.22
0.88 0.86 0.70 0.62 0.43 0.50 0.51 0.59
0.86 0.90 0.75 0.66 0.20 0.25 0.17 0.27
0.35 0.36 0.24 0.18 0.79 0.82 0.07 0.11
0.70 0.72 0.54 0.45 0.33 0.38 0.15 0.25
0.16 0.17 0.10 0.07 0.94 0.95 0.10 0.08
0.73 0.76 0.62 0.53 0.38 0.42 0.14 0.22
0.80 0.71 0.62 0.57 0.17 0.26 0.86 0.89
0.59 0.60 0.42 0.35 0.68 0.72 0.20 0.28
0.73 0.77 0.60 0.50 0.25 0.30 0.10 0.19
0.94 0.94 0.82 0.75 0.16 0.20 0.32 0.47
0.64 0.51 0.39 0.36 0.44 0.49 0.67 0.85
0.90 0.84 0.69 0.63 0.26 0.33 0.62 0.74
0.86 0.90 0.76 0.67 0.19 0.23 0.17 0.27
0.92 0.96 0.91 0.84 0.21 0.25 0.24 0.33
0.64 0.67 0.53 0.44 0.62 0.66 0.13 0.19
0.82 0.80 0.60 0.51 0.43 0.50 0.47 0.53
0.67 0.70 0.51 0.42 0.37 0.42 0.11 0.20
0.84 0.89 0.76 0.67 0.17 0.21 0.13 0.24
0.41 0.43 0.32 0.25 0.81 0.83 0.11 0.14
0.79 0.71 0.68 0.65 0.24 0.30 0.77 0.81
0.91 0.96 0.91 0.85 0.14 0.17 0.18 0.28
0.76 0.79 0.58 0.48 0.18 0.23 0.13 0.23
0.80 0.72 0.48 0.39 0.20 0.31 0.80 0.83
0.70 0.60 0.42 0.35 0.20 0.30 0.85 0.85
0.78 0.80 0.64 0.54 0.28 0.37 0.49 0.42
0.61 0.64 0.49 0.41 0.61 0.65 0.12 0.19
0.77 0.80 0.64 0.55 0.33 0.38 0.17 0.27
0.46 0.47 0.33 0.26 0.65 0.69 0.10 0.17
0.72 0.68 0.58 0.51 0.67 0.73 0.60 0.58
];

% Plot heatmap
figure('Position',[25 25 1000 1000]);
imagesc(data);
colormap([linspace(1,0,256)', linspace(1,0,256)', ones(256,1)]);
colorbar;
caxis([0 1]);
set(gca, 'YDir', 'normal');
set(gca, 'XAxisLocation', 'top');
xticks(1:numel(factors));
yticks(1:numel(studies));
xticklabels(factors);
yticklabels(studies);
ax = gca;
ax.FontSize = 10;
ax.TickLength = [0 0];
ax.XTickLabelRotation = 45;
textStrings = strtrim(cellstr(num2str(data(:), '%.2f')));
[x, y] = meshgrid(1:size(data,2), 1:size(data,1));
hStrings = text(x(:), y(:), textStrings(:), ...
    'HorizontalAlignment', 'center', 'FontSize', 8);
midValue = mean(get(gca,'CLim'));
textColors = repmat(data(:) < midValue, 1, 3);
set(hStrings, {'Color'}, num2cell(textColors, 2));
xlabel('PMF Factors');
ylabel('Studies');
title('');
box on
