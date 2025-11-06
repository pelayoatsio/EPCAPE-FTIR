%Author: Christian Pelayo
%Affiliation: Scripps Institution of Oceanography
%Purpose: Reads in and plots PMF solution spectra
%Makes Figure 3 spectra
%Date Last Edited: 11/05/25

% Clear workspace
clear
clc
close all

%Get wavenumber
cd 'C:\PMF\090825PM1Sol'
wavenumber = table2array(readtable('variables.TXT'));

%Getting factors
cd 'C:\PMF\100625SolAmmSub30\soln_094'
F_Table = readtable('F_FACTOR.TXT');
F_Array = table2array(F_Table);

%Normalized F_Array
F_Array = F_Array ./ max(F_Array, [], 2);

%Extract literature factors
cd 'D:\EPCAPE Week 012025\FactorSpectra'
Hawkins2010aMarine = readtable('Hawkins2010aMarine.csv');
Hawkins2010aCombustion = readtable('Hawkins2010aCombustion.csv');
%Need to normalize
Hawkins2010aMarine.y = Hawkins2010aMarine.y / max(Hawkins2010aMarine.y);
Hawkins2010aCombustion.y = Hawkins2010aCombustion.y / max(Hawkins2010aCombustion.y);
Hawkins2010bPollutedMarine = readtable('Hawkins2010bPollutedMarine.csv')
Hawkins2010bFossilFuelCombustion = readtable('Hawkins2010bFossilFuelCombustion.csv')
Hawkins2010bBiomassBurning = readtable('Hawkins2010bBiomassBurning.csv')
Schwartz2010Combustion = readtable('Schwartz2010Combustion.csv');
Schwartz2010Biogenic = readtable('Schwartz2010Biogenic.csv');
Schwartz2010Combustion.y = Schwartz2010Combustion.y / max(Schwartz2010Combustion.y);
Schwartz2010Biogenic.y = Schwartz2010Biogenic.y / max(Schwartz2010Biogenic.y);
Shaw2010OceanDerived = readtable('Shaw2010OceanDerived.csv');
Shaw2010MixedCombustion = readtable('Shaw2010MixedCombustion.csv');
Frossard2011ICEALOTCombustion = readtable('Frossard2011ICEALOTCombustion.csv');
Frossard2011ICEALOTMarine = readtable('Frossard2011ICEALOTMarine.csv');
Takahama2011Combustion = readtable('Takahama2011Combustion.csv');
Takahama2011BiomassBurning = readtable('Takahama2011BiomassBurning.csv');
Takahama2011Biogenic = readtable('Takahama2011Biogenic.csv');
Takahama2011Combustion.y = Takahama2011Combustion.y / max(Takahama2011Combustion.y);
Takahama2011BiomassBurning.y = Takahama2011BiomassBurning.y / max(Takahama2011BiomassBurning.y);
Takahama2011Biogenic.y = Takahama2011Biogenic.y / max(Takahama2011Biogenic.y);
Corrigan2013FossilFuel1 = readtable('Corrigan2013FossilFuel1.csv');
Corrigan2013FossilFuel2 = readtable('Corrigan2013FossilFuel2.csv');
Corrigan2013BiomassBurning = readtable('Corrigan2013BiomassBurning.csv');
Corrigan2013Biogenic = readtable('Corrigan2013Biogenic.csv');
Takahama2013FF1 = readtable('Takahama2013FF1.csv');
Takahama2013FF2 = readtable('Takahama2013FF2.csv');
Takahama2013BB = readtable('Takahama2013BB.csv');
Takahama2013Marine = readtable('Takahama2013Marine.csv');
Kuzmiakova2017Processed1 = readtable('Kuzmiakova2017Processed1.csv');
Kuzmiakova2017Processed2 = readtable('Kuzmiakova2017Processed2.csv');
Kuzmiakova2017Hydroxyl = readtable('Kuzmiakova2017Hydroxyl.csv');
Kuzmiakova2017Hydrocarbon = readtable('Kuzmiakova2017Hydrocarbon.csv');
Chen2018FontanaDDS = readtable('Chen2018FontanaDDS.csv');
Chen2018FontanaFFC = readtable('Chen2018FontanaFFC.csv');
Chen2018FontanaMC = readtable('Chen2018FontanaMC.csv');
Chen2018FresnoBB = readtable('Chen2018FresnoBB.csv');
Liu2018aFFC = readtable('Liu2018aFFC.csv');
Liu2018aMS = readtable('Liu2018aMS.csv');
Xia2022VegetativeDetritus = readtable('Xia2022VegetativeDetritus.csv');
Xia2022AgedFFC = readtable('Xia2022AgedFFC.csv');
Xia2022BB = readtable('Xia2022BB.csv');

%Interpolate
% Extract the existing x and y
x = Hawkins2010aMarine.x;
y = Hawkins2010aMarine.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Hawkins2010aMarine = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
if ismember('x', Hawkins2010aCombustion.Properties.VariableNames)
    % Find unique rows based on the 'x' variable
    [~, uniqueIdx] = unique(Hawkins2010aCombustion.x, 'stable'); 
    % Keep only rows with unique 'x' values
    Hawkins2010aCombustion = Hawkins2010aCombustion(uniqueIdx, :);
end
x = Hawkins2010aCombustion.x;
y = Hawkins2010aCombustion.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Hawkins2010aCombustion = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
if ismember('x', Hawkins2010bFossilFuelCombustion.Properties.VariableNames)
    % Find unique rows based on the 'x' variable
    [~, uniqueIdx] = unique(Hawkins2010bFossilFuelCombustion.x, 'stable'); 
    % Keep only rows with unique 'x' values
    Hawkins2010bFossilFuelCombustion = Hawkins2010bFossilFuelCombustion(uniqueIdx, :);
end
x = Hawkins2010bFossilFuelCombustion.x;
y = Hawkins2010bFossilFuelCombustion.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Hawkins2010bFossilFuelCombustion = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
if ismember('x', Hawkins2010bPollutedMarine.Properties.VariableNames)
    % Find unique rows based on the 'x' variable
    [~, uniqueIdx] = unique(Hawkins2010bPollutedMarine.x, 'stable'); 
    % Keep only rows with unique 'x' values
    Hawkins2010bPollutedMarine = Hawkins2010bPollutedMarine(uniqueIdx, :);
end
x = Hawkins2010bPollutedMarine.x;
y = Hawkins2010bPollutedMarine.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Hawkins2010bPollutedMarine = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
if ismember('x', Hawkins2010bBiomassBurning.Properties.VariableNames)
    % Find unique rows based on the 'x' variable
    [~, uniqueIdx] = unique(Hawkins2010bBiomassBurning.x, 'stable'); 
    % Keep only rows with unique 'x' values
    Hawkins2010bBiomassBurning = Hawkins2010bBiomassBurning(uniqueIdx, :);
end
x = Hawkins2010bBiomassBurning.x;
y = Hawkins2010bBiomassBurning.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Hawkins2010bBiomassBurning = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
[~, uniqueIdx] = unique(Schwartz2010Combustion.x, 'stable'); 
Schwartz2010Combustion = Schwartz2010Combustion(uniqueIdx, :);
x = Schwartz2010Combustion.x;
y = Schwartz2010Combustion.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Schwartz2010Combustion = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
[~, uniqueIdx] = unique(Schwartz2010Biogenic.x, 'stable'); 
Schwartz2010Biogenic = Schwartz2010Biogenic(uniqueIdx, :);
x = Schwartz2010Biogenic.x;
y = Schwartz2010Biogenic.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Schwartz2010Biogenic = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
x = Shaw2010MixedCombustion.x;
y = Shaw2010MixedCombustion.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Shaw2010MixedCombustion = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
[~, uniqueIdx] = unique(Shaw2010OceanDerived.x, 'stable'); 
Shaw2010OceanDerived = Shaw2010OceanDerived(uniqueIdx, :);
x = Shaw2010OceanDerived.x;
y = Shaw2010OceanDerived.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Shaw2010OceanDerived = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
[~, uniqueIdx] = unique(Frossard2011ICEALOTCombustion.x, 'stable'); 
Frossard2011ICEALOTCombustion = Frossard2011ICEALOTCombustion(uniqueIdx, :);
x = Frossard2011ICEALOTCombustion.x;
y = Frossard2011ICEALOTCombustion.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Frossard2011ICEALOTCombustion = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
[~, uniqueIdx] = unique(Frossard2011ICEALOTMarine.x, 'stable'); 
Frossard2011ICEALOTMarine = Frossard2011ICEALOTMarine(uniqueIdx, :);
x = Frossard2011ICEALOTMarine.x;
y = Frossard2011ICEALOTMarine.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Frossard2011ICEALOTMarine = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
[~, uniqueIdx] = unique(Takahama2011Combustion.x, 'stable'); 
Takahama2011Combustion = Takahama2011Combustion(uniqueIdx, :);
x = Takahama2011Combustion.x;
y = Takahama2011Combustion.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Takahama2011Combustion = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
[~, uniqueIdx] = unique(Takahama2011BiomassBurning.x, 'stable'); 
Takahama2011BiomassBurning = Takahama2011BiomassBurning(uniqueIdx, :);
x = Takahama2011BiomassBurning.x;
y = Takahama2011BiomassBurning.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Takahama2011BiomassBurning = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
x = Takahama2011Biogenic.x;
y = Takahama2011Biogenic.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Takahama2011Biogenic = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
[~, uniqueIdx] = unique(Corrigan2013FossilFuel1.x, 'stable'); 
Corrigan2013FossilFuel1 = Corrigan2013FossilFuel1(uniqueIdx, :);
x = Corrigan2013FossilFuel1.x;
y = Corrigan2013FossilFuel1.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Corrigan2013FossilFuel1 = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
[~, uniqueIdx] = unique(Corrigan2013FossilFuel2.x, 'stable'); 
Corrigan2013FossilFuel2 = Corrigan2013FossilFuel2(uniqueIdx, :);
x = Corrigan2013FossilFuel2.x;
y = Corrigan2013FossilFuel2.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Corrigan2013FossilFuel2 = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
[~, uniqueIdx] = unique(Corrigan2013BiomassBurning.x, 'stable'); 
Corrigan2013BiomassBurning = Corrigan2013BiomassBurning(uniqueIdx, :);
x = Corrigan2013BiomassBurning.x;
y = Corrigan2013BiomassBurning.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Corrigan2013BiomassBurning = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
[~, uniqueIdx] = unique(Corrigan2013Biogenic.x, 'stable'); 
Corrigan2013Biogenic = Corrigan2013Biogenic(uniqueIdx, :);
x = Corrigan2013Biogenic.x;
y = Corrigan2013Biogenic.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Corrigan2013Biogenic = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
[~, uniqueIdx] = unique(Takahama2013FF1.x, 'stable'); 
Takahama2013FF1 = Takahama2013FF1(uniqueIdx, :);
x = Takahama2013FF1.x;
y = Takahama2013FF1.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Takahama2013FF1 = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
x = Takahama2013FF2.x;
y = Takahama2013FF2.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Takahama2013FF2 = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
x = Takahama2013Marine.x;
y = Takahama2013Marine.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Takahama2013Marine = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
[~, uniqueIdx] = unique(Takahama2013BB.x, 'stable'); 
Takahama2013BB = Takahama2013BB(uniqueIdx, :);
x = Takahama2013BB.x;
y = Takahama2013BB.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Takahama2013BB = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
x = Kuzmiakova2017Processed1.x;
y = Kuzmiakova2017Processed1.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Kuzmiakova2017Processed1 = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
x = Kuzmiakova2017Processed2.x;
y = Kuzmiakova2017Processed2.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Kuzmiakova2017Processed2 = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
[~, uniqueIdx] = unique(Kuzmiakova2017Hydroxyl.x, 'stable'); 
Kuzmiakova2017Hydroxyl = Kuzmiakova2017Hydroxyl(uniqueIdx, :);
x = Kuzmiakova2017Hydroxyl.x;
y = Kuzmiakova2017Hydroxyl.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Kuzmiakova2017Hydroxyl = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
[~, uniqueIdx] = unique(Kuzmiakova2017Hydrocarbon.x, 'stable'); 
Kuzmiakova2017Hydrocarbon = Kuzmiakova2017Hydrocarbon(uniqueIdx, :);
x = Kuzmiakova2017Hydrocarbon.x;
y = Kuzmiakova2017Hydrocarbon.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Kuzmiakova2017Hydrocarbon = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
[~, uniqueIdx] = unique(Chen2018FontanaDDS.x, 'stable'); 
Chen2018FontanaDDS = Chen2018FontanaDDS(uniqueIdx, :);
x = Chen2018FontanaDDS.x;
y = Chen2018FontanaDDS.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Chen2018FontanaDDS = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
x = Chen2018FontanaFFC.x;
y = Chen2018FontanaFFC.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Chen2018FontanaFFC = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
x = Chen2018FontanaMC.x;
y = Chen2018FontanaMC.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Chen2018FontanaMC = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
[~, uniqueIdx] = unique(Chen2018FresnoBB.x, 'stable'); 
Chen2018FresnoBB = Chen2018FresnoBB(uniqueIdx, :);
x = Chen2018FresnoBB.x;
y = Chen2018FresnoBB.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Chen2018FresnoBB = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
[~, uniqueIdx] = unique(Liu2018aFFC.x, 'stable'); 
Liu2018aFFC = Liu2018aFFC(uniqueIdx, :);
x = Liu2018aFFC.x;
y = Liu2018aFFC.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Liu2018aFFC = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
[~, uniqueIdx] = unique(Liu2018aMS.x, 'stable'); 
Liu2018aMS = Liu2018aMS(uniqueIdx, :);
x = Liu2018aMS.x;
y = Liu2018aMS.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Liu2018aMS = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
[~, uniqueIdx] = unique(Xia2022AgedFFC.x, 'stable'); 
Xia2022AgedFFC = Xia2022AgedFFC(uniqueIdx, :);
x = Xia2022AgedFFC.x;
y = Xia2022AgedFFC.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Xia2022AgedFFC = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
x = Xia2022VegetativeDetritus.x;
y = Xia2022VegetativeDetritus.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Xia2022VegetativeDetritus = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});
x = Xia2022BB.x;
y = Xia2022BB.y;
y_rescaled = interp1(x, y, wavenumber, 'linear', 'extrap');
Xia2022BB = table(wavenumber, y_rescaled, 'VariableNames', {'x', 'y'});

%Set negatives to 0
Hawkins2010aMarine.y(Hawkins2010aMarine.y < 0) = 0;
Hawkins2010aCombustion.y(Hawkins2010aCombustion.y < 0) = 0;
Hawkins2010bFossilFuelCombustion.y(Hawkins2010bFossilFuelCombustion.y < 0) = 0;
Hawkins2010bPollutedMarine.y(Hawkins2010bPollutedMarine.y < 0) = 0;
Hawkins2010bBiomassBurning.y(Hawkins2010bBiomassBurning.y < 0) = 0;
Schwartz2010Combustion.y(Schwartz2010Combustion.y < 0) = 0;
Schwartz2010Biogenic.y(Schwartz2010Biogenic.y < 0) = 0;
Shaw2010OceanDerived.y(Shaw2010OceanDerived.y < 0) = 0;
Shaw2010MixedCombustion.y(Shaw2010MixedCombustion.y < 0) = 0;
Frossard2011ICEALOTCombustion.y(Frossard2011ICEALOTCombustion.y < 0) = 0;
Frossard2011ICEALOTMarine.y(Frossard2011ICEALOTMarine.y < 0) = 0;
Takahama2011Combustion.y(Takahama2011Combustion.y < 0) = 0;
Takahama2011BiomassBurning.y(Takahama2011BiomassBurning.y < 0) = 0;
Takahama2011Biogenic.y(Takahama2011Biogenic.y < 0) = 0;
Corrigan2013FossilFuel1.y(Corrigan2013FossilFuel1.y < 0) = 0;
Corrigan2013FossilFuel2.y(Corrigan2013FossilFuel2.y < 0) = 0;
Corrigan2013BiomassBurning.y(Corrigan2013BiomassBurning.y < 0) = 0;
Corrigan2013Biogenic.y(Corrigan2013Biogenic.y < 0) = 0;
Takahama2013FF1.y(Takahama2013FF1.y < 0) = 0;
Takahama2013FF2.y(Takahama2013FF2.y < 0) = 0;
Takahama2013BB.y(Takahama2013BB.y < 0) = 0;
Takahama2013Marine.y(Takahama2013Marine.y < 0) = 0;
Kuzmiakova2017Processed1.y(Kuzmiakova2017Processed1.y < 0) = 0;
Kuzmiakova2017Processed2.y(Kuzmiakova2017Processed2.y < 0) = 0;
Kuzmiakova2017Hydroxyl.y(Kuzmiakova2017Hydroxyl.y < 0) = 0;
Kuzmiakova2017Hydrocarbon.y(Kuzmiakova2017Hydrocarbon.y < 0) = 0;
Chen2018FontanaDDS.y(Chen2018FontanaDDS.y < 0) = 0;
Chen2018FontanaFFC.y(Chen2018FontanaFFC.y < 0) = 0;
Chen2018FontanaMC.y(Chen2018FontanaMC.y < 0) = 0;
Chen2018FresnoBB.y(Chen2018FresnoBB.y < 0) = 0;
Liu2018aFFC.y(Liu2018aFFC.y < 0) = 0;
Liu2018aMS.y(Liu2018aMS.y < 0) = 0;
Xia2022VegetativeDetritus.y(Xia2022VegetativeDetritus.y < 0) = 0;
Xia2022AgedFFC.y(Xia2022AgedFFC.y < 0) = 0;
Xia2022BB.y(Xia2022BB.y < 0) = 0;

%Append
AllSpectra = [];
AllSpectra = [AllSpectra;Hawkins2010aCombustion.y'];
AllSpectra = [AllSpectra;Hawkins2010aMarine.y'];
AllSpectra = [AllSpectra;Hawkins2010bFossilFuelCombustion.y'];
AllSpectra = [AllSpectra;Hawkins2010bPollutedMarine.y'];
AllSpectra = [AllSpectra;Hawkins2010bBiomassBurning.y'];
AllSpectra = [AllSpectra;Schwartz2010Combustion.y'];
AllSpectra = [AllSpectra;Schwartz2010Biogenic.y'];
AllSpectra = [AllSpectra;Shaw2010MixedCombustion.y'];
AllSpectra = [AllSpectra;Shaw2010OceanDerived.y'];
AllSpectra = [AllSpectra;Frossard2011ICEALOTCombustion.y'];
AllSpectra = [AllSpectra;Frossard2011ICEALOTMarine.y'];
AllSpectra = [AllSpectra;Takahama2011Combustion.y'];
AllSpectra = [AllSpectra;Takahama2011BiomassBurning.y'];
AllSpectra = [AllSpectra;Takahama2011Biogenic.y'];
AllSpectra = [AllSpectra;Corrigan2013FossilFuel1.y'];
AllSpectra = [AllSpectra;Corrigan2013FossilFuel2.y'];
AllSpectra = [AllSpectra;Corrigan2013BiomassBurning.y'];
AllSpectra = [AllSpectra;Corrigan2013Biogenic.y'];
AllSpectra = [AllSpectra;Takahama2013FF1.y'];
AllSpectra = [AllSpectra;Takahama2013FF2.y'];
AllSpectra = [AllSpectra;Takahama2013Marine.y'];
AllSpectra = [AllSpectra;Takahama2013BB.y'];
AllSpectra = [AllSpectra;Kuzmiakova2017Processed1.y'];
AllSpectra = [AllSpectra;Kuzmiakova2017Processed2.y'];
AllSpectra = [AllSpectra;Kuzmiakova2017Hydroxyl.y'];
AllSpectra = [AllSpectra;Kuzmiakova2017Hydrocarbon.y'];
AllSpectra = [AllSpectra;Chen2018FontanaFFC.y'];
AllSpectra = [AllSpectra;Chen2018FontanaMC.y'];
AllSpectra = [AllSpectra;Chen2018FontanaDDS.y'];
AllSpectra = [AllSpectra;Chen2018FresnoBB.y'];
AllSpectra = [AllSpectra;Liu2018aFFC.y'];
AllSpectra = [AllSpectra;Liu2018aMS.y'];
AllSpectra = [AllSpectra;Xia2022AgedFFC.y'];
AllSpectra = [AllSpectra;Xia2022VegetativeDetritus.y'];
AllSpectra = [AllSpectra;Xia2022BB.y'];

%Calc Cosine Similarity
% Initialize CosineSimilarity array
CosineSimilarity = zeros(size(AllSpectra, 1), size(F_Array, 1));

% Loop through each row of F_Array
for i = 1:size(F_Array, 1)
    % Get the current row of F_Array
    rowF = F_Array(i, :);
    
    % Loop through each row of AllSpectra
    for j = 1:size(AllSpectra, 1)
        % Get the current row of AllSpectra
        rowAllSpectra = AllSpectra(j, :);
        
        % Compute dot product and norms
        dotProduct = dot(rowF, rowAllSpectra);
        normProduct = norm(rowF) * norm(rowAllSpectra);
        
        % Calculate cosine similarity (handle potential division by zero)
        if normProduct == 0
            CosineSimilarity(j, i) = 0; % Assign 0 if any vector is zero
        else
            CosineSimilarity(j, i) = dotProduct / normProduct;
        end
    end
end


% Round the CosineSimilarity array to the 2nd decimal place
CosineSimilarity = round(CosineSimilarity, 3);
% get maximum values and their indexes for each column
[maxVals, maxIdx] = max(CosineSimilarity, [], 1);

%Display Cos Sim
disp('Indexes of maximum values for each column:')
disp(maxIdx)
disp('Maximum values for each column:')
disp(maxVals)

%% Figure 3
figure('Position', [100, 100, 1800, 600]);
t = tiledlayout(2, 4);
t.TileSpacing = 'compact';

% Loop through each row of F_Array to create subplots and reverse x-axis
for i = 1:8
    nexttile(i); % Move to the next tile
    hold on;   
    box on;
    xlim([1500 3700])
    set(gca, 'XDir', 'reverse');
end

nexttile(2+4)
plot(wavenumber, F_Array(2, :),'k-', 'LineWidth', 1.5); % Plot the row against wavenumber
plot(wavenumber, AllSpectra(27,:),'k--','LineWidth',1.0); %Chen 2018 Fontana FFC 0.95
yticklabels('')
text(0.99, 0.95, {'Chen 2018 Fontana FFC', 'Cos Sim = 0.91'}, ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'top', ...
    'FontUnits', 'points', ...   % prevents scaling on save
    'FontSize', 12, ...
    'FontWeight', 'bold');
% Add text to the top-right corner
xlim_values = xlim; % Get the x-axis limits
ylim_values = ylim; % Get the y-axis limits
% Define the position for the text
x_position = xlim_values(2); % Rightmost x-coordinate
y_position = ylim_values(2); % Topmost y-coordinate

nexttile(3+4)
plot(wavenumber, F_Array(3, :),'k-', 'LineWidth', 1.5); % Plot the row against wavenumber
plot(wavenumber, AllSpectra(11,:),'k--','LineWidth',1.0); %Shaw 2010 Ocean Derived 0.97
yticklabels('')
text(0.95, 0.95, {'Frossard 2011 ICEALOT Marine', 'Cos Sim = 0.94'}, ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'top', ...
    'FontUnits', 'points', ...   % prevents scaling on save
    'FontSize', 12, ...
    'FontWeight', 'bold');

nexttile(4+4)
plot(wavenumber, F_Array(4, :),'k-', 'LineWidth', 1.5); % Plot the row against wavenumber
plot(wavenumber, AllSpectra(13,:),'k--','LineWidth',1.0); %Takahama 2011 Biomass Burning 0.91
yticklabels('')
text(0.05, 0.95, {'Takahama 2010 BB', 'Cos Sim = 0.86'}, ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'top', ...
    'FontUnits', 'points', ...   % prevents scaling on save
    'FontSize', 12, ...
    'FontWeight', 'bold');

nexttile(1+4)
plot(wavenumber, F_Array(1, :),'k-', 'LineWidth', 1.5); % Plot the row against wavenumber
plot(wavenumber, AllSpectra(16,:),'k--','LineWidth',1.0); %Hawkins 2010a Combustion 0.99
ylabel({'Mt. Soledad','<1 µm'},'fontsize',10,'fontweight','bold')
text(0.8, 0.95, {'Corrigan 2013 FF2', 'Cos Sim = 0.98'}, ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'top', ...
    'FontUnits', 'points', ...   % prevents scaling on save
    'FontSize', 12, ...
    'FontWeight', 'bold');

%%
%%Redo for Pier
%Get wavenumber
cd 'C:\PMF\090825PM1Pier'
wavenumber = table2array(readtable('variables.TXT'));

%Getting factors
cd 'C:\PMF\100625PierAmmSub30v2\soln_094'
F_Table = readtable('F_FACTOR.TXT');
F_Array = table2array(F_Table);

%
%Normalized F_Array
F_Array = F_Array ./ max(F_Array, [], 2);



%Calc Cosine Similarity
CosineSimilarity = zeros(size(AllSpectra, 1), size(F_Array, 1));
% Loop through each row of F_Array
for i = 1:size(F_Array, 1)
    % Get the current row of F_Array
    rowF = F_Array(i, :);
    
    % Loop through each row of AllSpectra
    for j = 1:size(AllSpectra, 1)
        % Get the current row of AllSpectra
        rowAllSpectra = AllSpectra(j, :);
        
        % Compute dot product and norms
        dotProduct = dot(rowF, rowAllSpectra);
        normProduct = norm(rowF) * norm(rowAllSpectra);
        
        % Calculate cosine similarity (handle potential division by zero)
        if normProduct == 0
            CosineSimilarity(j, i) = 0; % Assign 0 if any vector is zero
        else
            CosineSimilarity(j, i) = dotProduct / normProduct;
        end
    end
end

% Round the CosineSimilarity array to the 2nd decimal place
CosineSimilarity = round(CosineSimilarity, 4);
% get maximum values and their indexes for each column
[maxVals, maxIdx] = max(CosineSimilarity, [], 1);

%Display Cos Sim
disp('Indexes of maximum values for each column:')
disp(maxIdx)

disp('Maximum values for each column:')
disp(maxVals)

% Plot Pier
nexttile(15-12)
plot(wavenumber, F_Array(1, :),'k-', 'LineWidth', 1.5); % Plot the row against wavenumber
plot(wavenumber, AllSpectra(11,:),'k--','LineWidth',1.0); %Xia 2022 Vegetative Detritus (0.97)   
yticklabels('')
title('DC','fontsize',14)
text(0.20, 0.95, {'Frossard 2011 ICEALOT Marine', 'Cos Sim = 0.95'}, ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'top', ...
    'FontUnits', 'points', ...   % prevents scaling on save
    'FontSize', 12, ...
    'FontWeight', 'bold');
xticklabels('')

nexttile(16-12)
plot(wavenumber, F_Array(3, :),'k-', 'LineWidth', 1.5); % Plot the row against wavenumber
plot(wavenumber, AllSpectra(13,:),'k--','LineWidth',1.0); %Takahama 2011 Biomass Burning (0.94)     
yticklabels('')
title('BB','fontsize',14)
text(0.4, 0.95, {'Takahama 2011 BB', 'Cos Sim = 0.89'}, ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'top', ...
    'FontUnits', 'points', ...   % prevents scaling on save
    'FontSize', 12, ...
    'FontWeight', 'bold');
xticklabels('')

nexttile(14-12)
plot(wavenumber, F_Array(4, :),'k-', 'LineWidth', 1.5); % Plot the row against wavenumber
plot(wavenumber, AllSpectra(27,:),'k--','LineWidth',1.0); %Hawkins 2010a Combustion (0.99)
title('FF','fontsize',14)
yticklabels('')
text(1, 0.95, {'Chen 2018 Fontana FFC', 'Cos Sim = 0.85'}, ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'top', ...
    'FontUnits', 'points', ...   % prevents scaling on save
    'FontSize', 12, ...
    'FontWeight', 'bold');
xticklabels('')

nexttile(13-12)
plot(wavenumber, F_Array(2, :),'k-', 'LineWidth', 1.5); % Plot the row against wavenumber
plot(wavenumber, AllSpectra(20,:),'k--','LineWidth',1.0); %Hawkins 2010a Combustion (0.99)
ylabel({'Scripps Pier','<1 µm'},'fontsize',10,'fontweight','bold')
title('SC','fontsize',14)
text(0.95, 0.95, {'Takahama 2013 FF2', 'Cos Sim = 0.98'}, ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'top', ...
    'FontUnits', 'points', ...   % prevents scaling on save
    'FontSize', 12, ...
    'FontWeight', 'bold');
xticklabels('')

%%
exportgraphics(gcf, 'MainFigure1Spectra100525.png', 'Resolution', 600)