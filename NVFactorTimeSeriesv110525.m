%Author: Christian Pelayo
%Affiliation: Scripps Institution of Oceanography
%Purpose: Plots time series of NV PMF factors
%Makes Figure S4
%Date Last Edited: 11/05/25

clear
clc
close all

%Pie charts
customColors = [255/255 0 255/255; 0 0 255/255; 255/255 128/255 0; 0 1 0; 0 128/255 128/255];

%
%Get wavenumber
cd 'C:\PMF\082224PM1'
wavenumber = table2array(readtable('variables.TXT'));

%BASELINED PMF
%Getting factors
cd 'C:\PMF\082224PM1\soln_094'
G_Table = readtable('G_FACTOR.TXT');
F_Table = readtable('F_FACTOR.TXT');
G_Array_PM1 = table2array(G_Table);
F_Array_PM1 = table2array(F_Table);

%Plot factor spectra
figure('Position', [25, 25, 650, 800]);
numRows = size(F_Array_PM1, 1); % Number of rows in F_Array

for i = 1:numRows
    subplot(numRows, 1, i); % Create a subplot for each row
    plot(wavenumber, F_Array_PM1(i, :),'linewidth',2); % Plot the wavenumber against the current row of F_Array
    xlabel('Wavenumber');
    ylabel('Absorbance');
    title(['Factor ', num2str(i)]); % Title of each plot with row number
    set(gca, 'XDir', 'reverse'); % Reverse the direction of the x-axis
    grid on
    box on
end

cd 'D:\EPCAPE Correlations'
Conc_T = readtable('FTIRLibraryReuploadConc072924 - UCSDLibraryUploadBDL=0KeepUnidAlc1AcidSTDRep073024.csv');

cd 'C:\PMF\082224PM1'
fid = fopen('samples.txt', 'r');
samplenames = textscan(fid, '%s', 'Delimiter', '\n');
samplenames = samplenames{1};
% Find the matching rows based on FilterName in samplenames
[isMatch, idx] = ismember(samplenames, Conc_T.FilterID);

% Keep only rows that have a match, and rearrange them according to samplenames
Conc_T_Rearrange = Conc_T(idx(isMatch), :);
Conc_T_Rearrange.G_Factor_1 = G_Array_PM1(:,1);
Conc_T_Rearrange.G_Factor_2 = G_Array_PM1(:,2);
Conc_T_Rearrange.G_Factor_3 = G_Array_PM1(:,3);
Conc_T_Rearrange.G_Factor_4 = G_Array_PM1(:,4);
Conc_PM1 = Conc_T_Rearrange;

%Getting factors
cd 'C:\PMF\082224B05\soln_096'
G_Table = readtable('G_FACTOR.TXT');
F_Table = readtable('F_FACTOR.TXT');
G_Array_B05 = table2array(G_Table);
F_Array_B05 = table2array(F_Table);

%Plot factor spectra
figure('Position', [25, 25, 650, 800]);
numRows = size(F_Array_B05, 1); % Number of rows in F_Array

for i = 1:numRows
    subplot(numRows, 1, i); % Create a subplot for each row
    plot(wavenumber, F_Array_B05(i, :),'linewidth',2); % Plot the wavenumber against the current row of F_Array
    xlabel('Wavenumber');
    ylabel('Absorbance');
    title(['Factor ', num2str(i)]); % Title of each plot with row number
    set(gca, 'XDir', 'reverse'); % Reverse the direction of the x-axis
    grid on
    box on
end

cd 'D:\EPCAPE Correlations'
Conc_T = readtable('FTIRLibraryReuploadConc072924 - UCSDLibraryUploadBDL=0KeepUnidAlc1AcidSTDRep073024.csv');

cd 'C:\PMF\082224B05'
fid = fopen('samples.txt', 'r');
samplenames = textscan(fid, '%s', 'Delimiter', '\n');
samplenames = samplenames{1};
% Find the matching rows based on FilterName in samplenames
[isMatch, idx] = ismember(samplenames, Conc_T.FilterID);

% Keep only rows that have a match, and rearrange them according to samplenames
Conc_T_Rearrange = Conc_T(idx(isMatch), :);
Conc_T_Rearrange.G_Factor_1 = G_Array_B05(:,1);
Conc_T_Rearrange.G_Factor_2 = G_Array_B05(:,2);
Conc_T_Rearrange.G_Factor_3 = G_Array_B05(:,3);
Conc_T_Rearrange.G_Factor_4 = G_Array_B05(:,4);
Conc_B05 = Conc_T_Rearrange;

%Getting factors
cd 'C:\PMF\082224B18\soln_094'
G_Table = readtable('G_FACTOR.TXT');
F_Table = readtable('F_FACTOR.TXT');
G_Array_B18 = table2array(G_Table);
F_Array_B18 = table2array(F_Table);

%Plot factor spectra
figure('Position', [25, 25, 650, 800]);
numRows = size(F_Array_B18, 1); % Number of rows in F_Array

for i = 1:numRows
    subplot(numRows, 1, i); % Create a subplot for each row
    plot(wavenumber, F_Array_B18(i, :),'linewidth',2); % Plot the wavenumber against the current row of F_Array
    xlabel('Wavenumber');
    ylabel('Absorbance');
    title(['Factor ', num2str(i)]); % Title of each plot with row number
    set(gca, 'XDir', 'reverse'); % Reverse the direction of the x-axis
    grid on
    box on
end

cd 'D:\EPCAPE Correlations'
Conc_T = readtable('FTIRLibraryReuploadConc072924 - UCSDLibraryUploadBDL=0KeepUnidAlc1AcidSTDRep073024.csv');

cd 'C:\PMF\082224B18'
fid = fopen('samples.txt', 'r');
samplenames = textscan(fid, '%s', 'Delimiter', '\n');
samplenames = samplenames{1};
% Find the matching rows based on FilterName in samplenames
[isMatch, idx] = ismember(samplenames, Conc_T.FilterID);

% Keep only rows that have a match, and rearrange them according to samplenames
Conc_T_Rearrange = Conc_T(idx(isMatch), :);
Conc_T_Rearrange.G_Factor_1 = G_Array_B18(:,1);
Conc_T_Rearrange.G_Factor_2 = G_Array_B18(:,2);
Conc_T_Rearrange.G_Factor_3 = G_Array_B18(:,3);
Conc_T_Rearrange.G_Factor_4 = G_Array_B18(:,4);
Conc_B18 = Conc_T_Rearrange;

%Getting factors
cd 'C:\PMF\112624ALLPier\soln_094'
G_Table = readtable('G_FACTOR.TXT');
F_Table = readtable('F_FACTOR.TXT');
G_Array_Pier = table2array(G_Table);
F_Array_Pier = table2array(F_Table);

%Plot factor spectra
figure('Position', [25, 25, 650, 800]);
numRows = size(F_Array_Pier, 1); % Number of rows in F_Array

for i = 1:numRows
    subplot(numRows, 1, i); % Create a subplot for each row
    plot(wavenumber, F_Array_Pier(i, :),'linewidth',2); % Plot the wavenumber against the current row of F_Array
    xlabel('Wavenumber');
    ylabel('Absorbance');
    title(['Factor ', num2str(i)]); % Title of each plot with row number
    set(gca, 'XDir', 'reverse'); % Reverse the direction of the x-axis
    grid on
    box on
end

cd 'D:\EPCAPE Correlations'
Conc_T = readtable('FTIRLibraryReuploadConc072924 - UCSDLibraryUploadBDL=0KeepUnidAlc1AcidSTDRep073024.csv');

cd 'C:\PMF\112624ALLPier'
fid = fopen('samples.txt', 'r');
samplenames = textscan(fid, '%s', 'Delimiter', '\n');
samplenames = samplenames{1};
% Find the matching rows based on FilterName in samplenames
[isMatch, idx] = ismember(samplenames, Conc_T.FilterID);

% Keep only rows that have a match, and rearrange them according to samplenames
Conc_T_Rearrange = Conc_T(idx(isMatch), :);
Conc_T_Rearrange.G_Factor_1 = G_Array_Pier(:,1);
Conc_T_Rearrange.G_Factor_2 = G_Array_Pier(:,2);
Conc_T_Rearrange.G_Factor_3 = G_Array_Pier(:,3);
Conc_T_Rearrange.G_Factor_4 = G_Array_Pier(:,4);
Conc_Pier = Conc_T_Rearrange;

%AMM SUB PMF
%Getting factors
cd 'C:\PMF\100625SolAmmSub30\soln_094'
G_Table = readtable('G_FACTOR.TXT');
F_Table = readtable('F_FACTOR.TXT');
G_Array_PM1_AS = table2array(G_Table);
F_Array_PM1_AS = table2array(F_Table);

%Plot factor spectra
figure('Position', [25, 25, 650, 800]);
numRows = size(F_Array_PM1_AS, 1); % Number of rows in F_Array

for i = 1:numRows
    subplot(numRows, 1, i); % Create a subplot for each row
    plot(wavenumber, F_Array_PM1_AS(i, :),'linewidth',2); % Plot the wavenumber against the current row of F_Array
    xlabel('Wavenumber');
    ylabel('Absorbance');
    title(['Factor ', num2str(i)]); % Title of each plot with row number
    set(gca, 'XDir', 'reverse'); % Reverse the direction of the x-axis
    grid on
    box on
end

cd 'D:\EPCAPE Correlations'
Conc_T = readtable('FTIRLibraryReuploadConc072924 - UCSDLibraryUploadBDL=0KeepUnidAlc1AcidSTDRep073024.csv');

cd 'C:\PMF\090825PM1Sol'
fid = fopen('samples.txt', 'r');
samplenames = textscan(fid, '%s', 'Delimiter', '\n');
samplenames = samplenames{1};
% Find the matching rows based on FilterName in samplenames
[isMatch, idx] = ismember(samplenames, Conc_T.FilterID);

% Keep only rows that have a match, and rearrange them according to samplenames
Conc_T_Rearrange = Conc_T(idx(isMatch), :);
Conc_T_Rearrange.G_Factor_1 = G_Array_PM1_AS(:,1).*11.5;
Conc_T_Rearrange.G_Factor_2 = G_Array_PM1_AS(:,2).*5.43; %CHECKTHIS
Conc_T_Rearrange.G_Factor_3 = G_Array_PM1_AS(:,3).*6.36;
Conc_T_Rearrange.G_Factor_4 = G_Array_PM1_AS(:,4).*5.2;
Conc_PM1_AS = Conc_T_Rearrange;

%Getting factors
cd 'C:\PMF\090825B05Sol\soln_094'
G_Table = readtable('G_FACTOR.TXT');
F_Table = readtable('F_FACTOR.TXT');
G_Array_B05_AS = table2array(G_Table);
F_Array_B05_AS = table2array(F_Table);

%Plot factor spectra
figure('Position', [25, 25, 650, 800]);
numRows = size(F_Array_B05_AS, 1); % Number of rows in F_Array

for i = 1:numRows
    subplot(numRows, 1, i); % Create a subplot for each row
    plot(wavenumber, F_Array_B05_AS(i, :),'linewidth',2); % Plot the wavenumber against the current row of F_Array
    xlabel('Wavenumber');
    ylabel('Absorbance');
    title(['Factor ', num2str(i)]); % Title of each plot with row number
    set(gca, 'XDir', 'reverse'); % Reverse the direction of the x-axis
    grid on
    box on
end

cd 'D:\EPCAPE Correlations'
Conc_T = readtable('FTIRLibraryReuploadConc072924 - UCSDLibraryUploadBDL=0KeepUnidAlc1AcidSTDRep073024.csv');

cd 'C:\PMF\090825B05Sol'
fid = fopen('samples.txt', 'r');
samplenames = textscan(fid, '%s', 'Delimiter', '\n');
samplenames = samplenames{1};
% Find the matching rows based on FilterName in samplenames
[isMatch, idx] = ismember(samplenames, Conc_T.FilterID);

% Keep only rows that have a match, and rearrange them according to samplenames
Conc_T_Rearrange = Conc_T(idx(isMatch), :);
Conc_T_Rearrange.G_Factor_1 = G_Array_B05_AS(:,1).*4.54;
Conc_T_Rearrange.G_Factor_2 = G_Array_B05_AS(:,2).*2.75;
Conc_T_Rearrange.G_Factor_3 = G_Array_B05_AS(:,3).*4.6;
Conc_T_Rearrange.G_Factor_4 = G_Array_B05_AS(:,4).*3.96;
Conc_B05_AS = Conc_T_Rearrange;

%Getting factors
cd 'C:\PMF\090825B18Sol\soln_094'
G_Table = readtable('G_FACTOR.TXT');
F_Table = readtable('F_FACTOR.TXT');
G_Array_B18_AS = table2array(G_Table);
F_Array_B18_AS = table2array(F_Table);

%Plot factor spectra
figure('Position', [25, 25, 650, 800]);
numRows = size(F_Array_B18_AS, 1); % Number of rows in F_Array

for i = 1:numRows
    subplot(numRows, 1, i); % Create a subplot for each row
    plot(wavenumber, F_Array_B18_AS(i, :),'linewidth',2); % Plot the wavenumber against the current row of F_Array
    xlabel('Wavenumber');
    ylabel('Absorbance');
    title(['Factor ', num2str(i)]); % Title of each plot with row number
    set(gca, 'XDir', 'reverse'); % Reverse the direction of the x-axis
    grid on
    box on
end

cd 'D:\EPCAPE Correlations'
Conc_T = readtable('FTIRLibraryReuploadConc072924 - UCSDLibraryUploadBDL=0KeepUnidAlc1AcidSTDRep073024.csv');

cd 'C:\PMF\090825B18Sol'
fid = fopen('samples.txt', 'r');
samplenames = textscan(fid, '%s', 'Delimiter', '\n');
samplenames = samplenames{1};
% Find the matching rows based on FilterName in samplenames
[isMatch, idx] = ismember(samplenames, Conc_T.FilterID);

% Keep only rows that have a match, and rearrange them according to samplenames
Conc_T_Rearrange = Conc_T(idx(isMatch), :);
Conc_T_Rearrange.G_Factor_1 = G_Array_B18_AS(:,1).*6.6;
Conc_T_Rearrange.G_Factor_2 = G_Array_B18_AS(:,2).*2.34;
Conc_T_Rearrange.G_Factor_3 = G_Array_B18_AS(:,3).*4.04;
Conc_T_Rearrange.G_Factor_4 = G_Array_B18_AS(:,4).*3.77;
Conc_B18_AS = Conc_T_Rearrange;

%Getting factors
cd 'C:\PMF\100625PierAmmSub30v2\soln_094'
G_Table = readtable('G_FACTOR.TXT');
F_Table = readtable('F_FACTOR.TXT');
G_Array_Pier_AS = table2array(G_Table);
F_Array_Pier_AS = table2array(F_Table);

%Plot factor spectra
figure('Position', [25, 25, 650, 800]);
numRows = size(F_Array_Pier_AS, 1); % Number of rows in F_Array

for i = 1:numRows
    subplot(numRows, 1, i); % Create a subplot for each row
    plot(wavenumber, F_Array_Pier_AS(i, :),'linewidth',2); % Plot the wavenumber against the current row of F_Array
    xlabel('Wavenumber');
    ylabel('Absorbance');
    title(['Factor ', num2str(i)]); % Title of each plot with row number
    set(gca, 'XDir', 'reverse'); % Reverse the direction of the x-axis
    grid on
    box on
end

cd 'D:\EPCAPE Correlations'
Conc_T = readtable('FTIRLibraryReuploadConc072924 - UCSDLibraryUploadBDL=0KeepUnidAlc1AcidSTDRep073024.csv');

cd 'C:\PMF\090825PM1Pier'
fid = fopen('samples.txt', 'r');
samplenames = textscan(fid, '%s', 'Delimiter', '\n');
samplenames = samplenames{1};
% Find the matching rows based on FilterName in samplenames
[isMatch, idx] = ismember(samplenames, Conc_T.FilterID);

% Keep only rows that have a match, and rearrange them according to samplenames
Conc_T_Rearrange = Conc_T(idx(isMatch), :);
Conc_T_Rearrange.G_Factor_1 = G_Array_Pier_AS(:,1).*5.49;
Conc_T_Rearrange.G_Factor_2 = G_Array_Pier_AS(:,2).*8.18;
Conc_T_Rearrange.G_Factor_3 = G_Array_Pier_AS(:,3).*8.33;
Conc_T_Rearrange.G_Factor_4 = G_Array_Pier_AS(:,4).*4.32;
Conc_Pier_AS = Conc_T_Rearrange;

%%
%%3F B18
%Getting factors
cd 'C:\PMF\090825B18Sol\soln_067'
G_Table = readtable('G_FACTOR.TXT');
F_Table = readtable('F_FACTOR.TXT');
G_Array_B18_AS_3F = table2array(G_Table);
F_Array_B18_AS_3F = table2array(F_Table);

%Plot factor spectra
figure('Position', [25, 25, 650, 800]);
numRows = size(F_Array_B18_AS_3F, 1); % Number of rows in F_Array

for i = 1:numRows
    subplot(numRows, 1, i); % Create a subplot for each row
    plot(wavenumber, F_Array_B18_AS_3F(i, :),'linewidth',2); % Plot the wavenumber against the current row of F_Array
    xlabel('Wavenumber');
    ylabel('Absorbance');
    title(['Factor ', num2str(i)]); % Title of each plot with row number
    set(gca, 'XDir', 'reverse'); % Reverse the direction of the x-axis
    grid on
    box on
end

cd 'D:\EPCAPE Correlations'
Conc_T = readtable('FTIRLibraryReuploadConc072924 - UCSDLibraryUploadBDL=0KeepUnidAlc1AcidSTDRep073024.csv');

cd 'C:\PMF\090825B18Sol'
fid = fopen('samples.txt', 'r');
samplenames = textscan(fid, '%s', 'Delimiter', '\n');
samplenames = samplenames{1};
% Find the matching rows based on FilterName in samplenames
[isMatch, idx] = ismember(samplenames, Conc_T.FilterID);

% Keep only rows that have a match, and rearrange them according to samplenames
Conc_T_Rearrange = Conc_T(idx(isMatch), :);
Conc_T_Rearrange.G_Factor_1 = G_Array_B18_AS_3F(:,1).*6.6;
Conc_T_Rearrange.G_Factor_2 = G_Array_B18_AS_3F(:,2).*2.34;
Conc_T_Rearrange.G_Factor_3 = G_Array_B18_AS_3F(:,3).*4.04;
Conc_B18_AS_3F = Conc_T_Rearrange;

%%
%2F B18
%Getting factors
cd 'C:\PMF\090825B18Sol\soln_040'
G_Table = readtable('G_FACTOR.TXT');
F_Table = readtable('F_FACTOR.TXT');
G_Array_B18_AS_2F = table2array(G_Table);
F_Array_B18_AS_2F = table2array(F_Table);

%Plot factor spectra
figure('Position', [25, 25, 650, 800]);
numRows = size(F_Array_B18_AS_2F, 1); % Number of rows in F_Array

for i = 1:numRows
    subplot(numRows, 1, i); % Create a subplot for each row
    plot(wavenumber, F_Array_B18_AS_2F(i, :),'linewidth',2); % Plot the wavenumber against the current row of F_Array
    xlabel('Wavenumber');
    ylabel('Absorbance');
    title(['Factor ', num2str(i)]); % Title of each plot with row number
    set(gca, 'XDir', 'reverse'); % Reverse the direction of the x-axis
    grid on
    box on
end

cd 'D:\EPCAPE Correlations'
Conc_T = readtable('FTIRLibraryReuploadConc072924 - UCSDLibraryUploadBDL=0KeepUnidAlc1AcidSTDRep073024.csv');

cd 'C:\PMF\090825B18Sol'
fid = fopen('samples.txt', 'r');
samplenames = textscan(fid, '%s', 'Delimiter', '\n');
samplenames = samplenames{1};
% Find the matching rows based on FilterName in samplenames
[isMatch, idx] = ismember(samplenames, Conc_T.FilterID);

% Keep only rows that have a match, and rearrange them according to samplenames
Conc_T_Rearrange = Conc_T(idx(isMatch), :);
Conc_T_Rearrange.G_Factor_1 = G_Array_B18_AS_2F(:,1).*5.09;
Conc_T_Rearrange.G_Factor_2 = G_Array_B18_AS_2F(:,2).*7.48;
Conc_B18_AS_2F = Conc_T_Rearrange;

%%
%3F B05
%Getting factors
cd 'C:\PMF\090825B05Sol\soln_067'
G_Table = readtable('G_FACTOR.TXT');
F_Table = readtable('F_FACTOR.TXT');
G_Array_B05_AS_3F = table2array(G_Table);
F_Array_B05_AS_3F = table2array(F_Table);

%Plot factor spectra
figure('Position', [25, 25, 650, 800]);
numRows = size(F_Array_B05_AS_3F, 1); % Number of rows in F_Array

for i = 1:numRows
    subplot(numRows, 1, i); % Create a subplot for each row
    plot(wavenumber, F_Array_B05_AS_3F(i, :),'linewidth',2); % Plot the wavenumber against the current row of F_Array
    xlabel('Wavenumber');
    ylabel('Absorbance');
    title(['Factor ', num2str(i)]); % Title of each plot with row number
    set(gca, 'XDir', 'reverse'); % Reverse the direction of the x-axis
    grid on
    box on
end

cd 'D:\EPCAPE Correlations'
Conc_T = readtable('FTIRLibraryReuploadConc072924 - UCSDLibraryUploadBDL=0KeepUnidAlc1AcidSTDRep073024.csv');

cd 'C:\PMF\090825B05Sol'
fid = fopen('samples.txt', 'r');
samplenames = textscan(fid, '%s', 'Delimiter', '\n');
samplenames = samplenames{1};
% Find the matching rows based on FilterName in samplenames
[isMatch, idx] = ismember(samplenames, Conc_T.FilterID);

% Keep only rows that have a match, and rearrange them according to samplenames
Conc_T_Rearrange = Conc_T(idx(isMatch), :);
Conc_T_Rearrange.G_Factor_1 = G_Array_B05_AS_3F(:,1).*6.6;
Conc_T_Rearrange.G_Factor_2 = G_Array_B05_AS_3F(:,2).*2.34;
Conc_T_Rearrange.G_Factor_3 = G_Array_B05_AS_3F(:,3).*4.04;
Conc_B05_AS_3F = Conc_T_Rearrange;

%%
%2F B05
%Getting factors
cd 'C:\PMF\090825B05Sol\soln_040'
G_Table = readtable('G_FACTOR.TXT');
F_Table = readtable('F_FACTOR.TXT');
G_Array_B05_AS_2F = table2array(G_Table);
F_Array_B05_AS_2F = table2array(F_Table);

%Plot factor spectra
figure('Position', [25, 25, 650, 800]);
numRows = size(F_Array_B05_AS_2F, 1); % Number of rows in F_Array

for i = 1:numRows
    subplot(numRows, 1, i); % Create a subplot for each row
    plot(wavenumber, F_Array_B05_AS_2F(i, :),'linewidth',2); % Plot the wavenumber against the current row of F_Array
    xlabel('Wavenumber');
    ylabel('Absorbance');
    title(['Factor ', num2str(i)]); % Title of each plot with row number
    set(gca, 'XDir', 'reverse'); % Reverse the direction of the x-axis
    grid on
    box on
end

cd 'D:\EPCAPE Correlations'
Conc_T = readtable('FTIRLibraryReuploadConc072924 - UCSDLibraryUploadBDL=0KeepUnidAlc1AcidSTDRep073024.csv');

cd 'C:\PMF\090825B05Sol'
fid = fopen('samples.txt', 'r');
samplenames = textscan(fid, '%s', 'Delimiter', '\n');
samplenames = samplenames{1};
% Find the matching rows based on FilterName in samplenames
[isMatch, idx] = ismember(samplenames, Conc_T.FilterID);

% Keep only rows that have a match, and rearrange them according to samplenames
Conc_T_Rearrange = Conc_T(idx(isMatch), :);
Conc_T_Rearrange.G_Factor_1 = G_Array_B05_AS_2F(:,1).*4.62;
Conc_T_Rearrange.G_Factor_2 = G_Array_B05_AS_2F(:,2).*7.27;
Conc_B05_AS_2F = Conc_T_Rearrange;
%%
%Reorder by start
Conc_B05     = sortrows(Conc_B05,     'Start');
Conc_B05_AS  = sortrows(Conc_B05_AS,  'Start');
Conc_B18     = sortrows(Conc_B18,     'Start');
Conc_B18_AS  = sortrows(Conc_B18_AS,  'Start');
Conc_Pier    = sortrows(Conc_Pier,    'Start');
Conc_Pier_AS = sortrows(Conc_Pier_AS, 'Start');
Conc_PM1     = sortrows(Conc_PM1,     'Start');
Conc_PM1_AS  = sortrows(Conc_PM1_AS,  'Start');
Conc_B05_AS_3F  = sortrows(Conc_B05_AS_3F,  'Start');
Conc_B05_AS_2F  = sortrows(Conc_B05_AS_2F,  'Start');
Conc_B18_AS_3F  = sortrows(Conc_B18_AS_3F,  'Start');
Conc_B18_AS_2F  = sortrows(Conc_B18_AS_2F,  'Start');

%% Figure S4
figure('Position',[25 25 1000 1200])
% Create a 4x4 tiled layout
t = tiledlayout(4,4, 'TileSpacing','compact', 'Padding','compact');

% Left column (span all 4 rows in column 1)
ax1 = nexttile(t, [4 1]);  % span 4 rows, 1 column

% Make a 4x4 tiled layout
t = tiledlayout(4,4);

% FF1 spectra
ax1 = nexttile(t, [1 1]);  % span 1 row, 1 column
hold on
plot(wavenumber,F_Array_Pier_AS(2,:)./max(F_Array_Pier_AS(2,:)),'color',[0, 0, 0.5],'linewidth',2, 'LineStyle', '--')
plot(wavenumber,F_Array_PM1_AS(1,:)./max(F_Array_PM1_AS(1,:)),'color',[0, 0, 0.5],'linewidth',2, 'LineStyle', '-')
%plot(wavenumber,F_Array_B05_AS(3,:)./max(F_Array_B05_AS(3,:)),'color',[0, 0, 0.5],'linewidth',2, 'LineStyle', '-.')
%plot(wavenumber,F_Array_B18_AS(4,:)./max(F_Array_B18_AS(4,:)),'color',[0, 0, 0.5],'linewidth',2, 'LineStyle', ':')

box on; set(gca, 'XDir', 'reverse')
yl = ylim; xl = xlim;
% text(xl(1), yl(2), 'FF1','FontSize',12,'FontWeight','bold', ...
%     'HorizontalAlignment','left','VerticalAlignment','top');
xticklabels('')
ylim([0 1])
ax1.YAxis.FontSize = 12; % set only xtick labels fontsize

%FF1 time series
ax2 = nexttile(t, [1 3])
hold on
%yyaxis left
plot(Conc_Pier_AS.Start, smoothdata(Conc_Pier_AS.G_Factor_2,'movmean',5), ...
     'color',[0, 0, 0.5],'LineWidth',3, 'LineStyle', '--')
plot(Conc_PM1_AS.Start, smoothdata(Conc_PM1_AS.G_Factor_1,'movmean',5), ...
     'color',[0, 0, 0.5],'LineWidth',3, 'LineStyle', '-')
%ylabel('<1')
%yyaxis right
%plot(Conc_B05_AS.Start, smoothdata(Conc_B05_AS.G_Factor_3,'movmean',5), ...
%     'color',[0, 0, 0.5],'LineWidth',2, 'LineStyle', '-.')
%plot(Conc_B18_AS.Start, smoothdata(Conc_B18_AS.G_Factor_4,'movmean',5), ...
%     'color',[0, 0, 0.5],'LineWidth',2, 'LineStyle', ':')
%ylabel('<0.5 & <0.18')

box on; 

% text(xl(1), yl(2), 'FF1','FontSize',12,'FontWeight','bold', ...
%     'HorizontalAlignment','left','VerticalAlignment','top');

xticklabels('')
% FF2 spectra
ax3 = nexttile(t, [1 1]);
hold on
plot(wavenumber,F_Array_Pier_AS(4,:)./max(F_Array_Pier_AS(4,:)),'color',[0, 0.75, 1],'linewidth',2,'LineStyle', '--')
plot(wavenumber,F_Array_PM1_AS(2,:)./max(F_Array_PM1_AS(2,:)),'color',[0, 0.75, 1],'linewidth',2, 'LineStyle', '-')
%plot(wavenumber,F_Array_B05_AS_2F(2,:)./max(F_Array_B05_AS_2F(2,:)),'color',[0, 0.75, 1],'linewidth',2, 'LineStyle', '-.')
%plot(wavenumber,F_Array_B18_AS_2F(1,:)./max(F_Array_B18_AS_2F(1,:)),'color',[0, 0.75, 1],'linewidth',2, 'LineStyle', ':')

box on; set(gca, 'XDir', 'reverse')
ylabel('Normalized Absorbance                                    ','fontsize',16,'fontweight','bold'); ylim([0 1.2])
yl = ylim; xl = xlim;
% text(xl(1), yl(2), 'FF2','FontSize',12,'FontWeight','bold', ...
%     'HorizontalAlignment','left','VerticalAlignment','top');
xticklabels('')
ylim([0 1])
ax3.YAxis.FontSize = 12; % set only xtick labels fontsize

% FF2 time series
ax4 = nexttile(t, [1 3])
hold on
%yyaxis left
plot(Conc_Pier_AS.Start, smoothdata(Conc_Pier_AS.G_Factor_4,'movmean',5), ...
     'color',[0, 0.75, 1],'LineWidth',3, 'LineStyle', '--')
plot(Conc_PM1_AS.Start, smoothdata(Conc_PM1_AS.G_Factor_2,'movmean',5), ...
     'color',[0, 0.75, 1],'LineWidth',3, 'LineStyle', '-')
%ylabel('<1')
%yyaxis right
%plot(Conc_B05_AS_2F.Start, smoothdata(Conc_B05_AS_2F.G_Factor_2,'movmean',5), ...
%     'color',[0, 0.75, 1],'LineWidth',2, 'LineStyle', '-.')
%plot(Conc_B18_AS_2F.Start, smoothdata(Conc_B18_AS_2F.G_Factor_1,'movmean',5), ...
%     'color',[0, 0.75, 1],'LineWidth',2, 'LineStyle', ':')
ylabel('Mass Concentration (µg/m^3)                             ','fontsize',16','fontweight','bold')

box on; 
%ylabel('Mass Concentration (µg/m^3)','fontsize',16,'fontweight','bold')
yl = ylim; xl = xlim;
% text(xl(1), yl(2), 'FF2','FontSize',12,'FontWeight','bold', ...
%     'HorizontalAlignment','left','VerticalAlignment','top');
xticklabels('')
ylim([0 1.5])
hold on
p1 = plot(NaN,NaN,'-','Color',[0, 0, 0.5],'LineWidth',2);      % FF1
p2 = plot(NaN,NaN,'-','Color',[0, 0.75, 1],'LineWidth',2);     % FF2
p3 = plot(NaN,NaN,'-','Color',[1, 0.08, 0.58],'LineWidth',2);  % Dust-Correlated
p4 = plot(NaN,NaN,'-','Color',[0.5, 0, 0.13],'LineWidth',2);   % BB

% Add legend in northwest corner
legend([p1 p2 p3 p4], {'SC','FF','DC','BB'}, ...
    'Location','northwest','FontSize',12,'Box','off');
%ax4.YAxis.FontSize = 12; % set only xtick labels fontsize

% Dust-Correlated spectra
ax5 = nexttile(t, [1 1]);
hold on
plot(wavenumber,F_Array_Pier_AS(1,:)./max(F_Array_Pier_AS(1,:)),'color',[1, 0.08, 0.58],'linewidth',2, 'LineStyle', '--')
plot(wavenumber,F_Array_PM1_AS(3,:)./max(F_Array_PM1_AS(3,:)),'color',[1, 0.08, 0.58],'linewidth',2, 'LineStyle', '-')
%plot(wavenumber,F_Array_B05_AS(4,:)./max(F_Array_B05_AS(4,:)),'color',[1, 0.08, 0.58],'linewidth',2, 'LineStyle', '-.')
%plot(wavenumber,F_Array_B18_AS(3,:)./max(F_Array_B18_AS(3,:)),'color',[1, 0.08, 0.58],'linewidth',2, 'LineStyle', ':')

box on; set(gca, 'XDir', 'reverse'); ylim([0 1.2])
yl = ylim; xl = xlim;
% text(xl(1), yl(2), 'Dust-Correlated','FontSize',12,'FontWeight','bold', ...
%     'HorizontalAlignment','left','VerticalAlignment','top');
xticklabels('')
ylim([0 1])
ax5.YAxis.FontSize = 12; % set only xtick labels fontsize

% Dust-Correlated time series
ax6 = nexttile(t, [1 3])
hold on
%yyaxis left
plot(Conc_Pier.Start, smoothdata(Conc_Pier_AS.G_Factor_1,'movmean',5), ...
     'color',[1, 0.08, 0.58],'LineWidth',3, 'LineStyle', '--')
plot(Conc_PM1.Start, smoothdata(Conc_PM1_AS.G_Factor_3,'movmean',5), ...
     'color',[1, 0.08, 0.58],'LineWidth',3, 'LineStyle', '-')

%ylabel('<1')
%yyaxis right
% plot(Conc_B05.Start, smoothdata(Conc_B05_AS.G_Factor_4,'movmean',5), ...
%      'color',[1, 0.08, 0.58],'LineWidth',2, 'LineStyle', '-.')
% plot(Conc_B18.Start, smoothdata(Conc_B18_AS.G_Factor_3,'movmean',5), ...
%      'color',[1, 0.08, 0.58],'LineWidth',2, 'LineStyle', ':')


box on; %grid on
%ylabel('<0.5 & <0.18')


% text(xl(1), yl(2), 'Dust-Correlated','FontSize',12,'FontWeight','bold', ...
%     'HorizontalAlignment','left','VerticalAlignment','top');
ylim([0 2.0])
xticklabels('')

% BB spectra
ax7 = nexttile(t, [1 1]);
hold on
plot(wavenumber,F_Array_Pier_AS(3,:)./max(F_Array_Pier_AS(3,:)),'color',[0.5, 0, 0.13],'linewidth',2, 'LineStyle', '--')
plot(wavenumber,F_Array_PM1_AS(4,:)./max(F_Array_PM1_AS(4,:)),'color',[0.5, 0, 0.13],'linewidth',2, 'LineStyle', '-')
%plot(wavenumber,(F_Array_B05_AS_2F(1,:))./max((F_Array_B05_AS_2F(1,:))),'color',[0.5, 0, 0.13],'linewidth',2, 'LineStyle', '-.')
%plot(wavenumber,(F_Array_B18_AS_2F(2,:))./max((F_Array_B18_AS_2F(2,:))),'color',[0.5, 0, 0.13],'linewidth',2, 'LineStyle', ':')

box on; set(gca, 'XDir', 'reverse')
yl = ylim; xl = xlim;
% text(xl(1), yl(2), 'BB','FontSize',12,'FontWeight','bold', ...
%     'HorizontalAlignment','left','VerticalAlignment','top');
ylim([0 1])
ax7.YAxis.FontSize = 12; % set only xtick labels fontsize
%BB time series
ax8 = nexttile(t, [1 3])
hold on
%yyaxis left
plot(Conc_Pier_AS.Start, smoothdata(Conc_Pier_AS.G_Factor_3,'movmean',5), ...
     'Color',[0.5, 0, 0.13],'LineWidth',3, 'LineStyle', '--')
plot(Conc_PM1_AS.Start, smoothdata(Conc_PM1_AS.G_Factor_4,'movmean',5), ...
     'Color',[0.5, 0, 0.13],'LineWidth',3, 'LineStyle', '-')
%ylabel('<1')
%yyaxis right
%plot(Conc_B05_AS.Start, smoothdata(Conc_B05_AS_2F.G_Factor_1,'movmean',5), ...
%     'Color',[0.5, 0, 0.13],'LineWidth',2, 'LineStyle', '-.')
%plot(Conc_B18_AS.Start, smoothdata(Conc_B18_AS_2F.G_Factor_2,'movmean',5), ...
%     'Color',[0.5, 0, 0.13],'LineWidth',2, 'LineStyle', ':')
%ylabel('<0.5 & <0.18')
legend('Scripps Pier','Mt. Soledad','','', ...
       'fontsize',12,'box','off','location','northwest')
box on; %grid on
yl = ylim; xl = xlim;
% text(xl(1), yl(2), 'BB','FontSize',12,'FontWeight','bold', ...
%     'HorizontalAlignment','left','VerticalAlignment','top');

% Given data
x = Conc_PM1_AS.Start;
y = Conc_PM1_AS.G_Factor_4;

% === 1. Full data nanmean ===
mean_full = nanmean(y);

% === 2. Subset for Sept 21–28, 2023 ===
startDate = datetime(2023,9,21);
endDate   = datetime(2023,9,28);

mask = x >= startDate & x <= endDate;
mean_subset = nanmean(y(mask));

% Display results
fprintf('Full nanmean: %.3f\n', mean_full);
fprintf('Sept 21–28, 2023 nanmean: %.3f\n', mean_subset);

% Given data
x = Conc_Pier_AS.Start;
y = Conc_Pier_AS.G_Factor_3;

% === 1. Full data nanmean ===
mean_full = nanmean(y);

% === 2. Subset for Sept 21–28, 2023 ===
startDate = datetime(2023,9,21);
endDate   = datetime(2023,9,28);

mask = x >= startDate & x <= endDate;
mean_subset = nanmean(y(mask));

% Display results
fprintf('Full nanmean: %.3f\n', mean_full);
fprintf('Sept 21–28, 2023 nanmean: %.3f\n', mean_subset);
