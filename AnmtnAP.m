%% 
% Numerical simulation and visualisation

% how different groups of cancer cells respond when one or two drugs are used for treatment
% The four cell populations used in the model are:
% N   = cells that are still sensitive to both drugs
% R1  = cells that are resistant to Drug 1 only
% R2  = cells that are resistant to Drug 2 only
% R12 = cells that are resistant to both drugs

clear;
clc;
close all;

%% main model parameters

% these parameters describe the natural growth and death of cancer cells before the drugs are considered
birthRate = 0.20;         % Rate at which cancer cells divide, l
deathRate = 0.10;        % Natural cancer-cell death rate, d
mutationRate = 1e-4;     % Chance of a mutation occurring, mu

% tumour size description
detectionSize = 1e9;        % Tumour size when treatment begins M
initialTumourSize = 1e2;   % Starting tumour size N0

%effect of drugs on the cells
maximumDrugEffect = 0.50;  % max drug-killing rate (h)
halfEffectDrug1 = 1;      % Half-effect constant for Drug 1 (K1)
halfEffectDrug2 = 1;       % Half-effect constant for Drug 2 (K2)

% drug concentrations used in the treatment comparisons
drug1Monotherapy = 150;
drug1Combination = 150;
drug2CombinationLow = 1;
drug2CombinationHigh = 2;

% The treatment simulations will run from time 0 to time 30.
startTime = 0;
endTime = 30;
simulationTime = [startTime endTime];

%% 
% the animation will display the results every two time units
animationTime = 0:2:30;

%  number of frames that will be shown
numberOfFrames = length(animationTime);
animationPause = 0.05;
createVideo = true;
videoFileName = 'Cancer_Resistance_ODE_Animation.mp4';
videoFrameRate = 5;

%%  study how tumour turnover affects resistance
% the turnover ratio is d/l

% when this ratio is close to 1, many cells are being producedand lost even though the overall tumour may grow slowly
turnoverRatio = linspace(0,0.98,200);
% this term comes from theanalytical expression for the number of resistant cells present when treatment begins
resistanceFactor = (mutationRate*log(detectionSize/initialTumourSize)) ./(birthRate*(1-turnoverRatio));
% Estimate the populations resistant to one, two and three drugs.
resistanceOneDrug = detectionSize.*resistanceFactor;
resistanceTwoDrugs = detectionSize.*resistanceFactor.^2;
resistanceThreeDrugs = detectionSize.*resistanceFactor.^3;
figure( 'Name','Figure 3: Effect of Tumour Turnover','Position',[100 100 650 480], 'Color','w');
plot( turnoverRatio,log10(resistanceOneDrug),'LineWidth',1.8);

hold on;

plot( turnoverRatio, log10(resistanceTwoDrugs),'--','LineWidth',1.8);
plot( turnoverRatio,log10(resistanceThreeDrugs),'-.', 'LineWidth',1.8);
xlabel('Tumour turnover ratio (d/l)');
ylabel('Log_{10} resistant population at treatment start');
title('How Tumour Turnover Affects Drug Resistance');
legend('Resistance to 1 drug','Resistance to 2 drugs', 'Resistance to 3 drugs','Location','southeast');
xlim([0 1]);
ylim([2 9]);

grid on;
box on;

%% study other factors that affect resistance
% keep the death rate fixed while changing the mutation rate and the tumour size at detection
sensitivityDeathRate = 0.10;

%%  test mutation rates between 10^-10 and 10^-4
mutationRateRange = logspace(-10,-4,100);
% calculate the resistance factor for each mutation rate
mutationFactor = (mutationRateRange*log(detectionSize/initialTumourSize)) ./(birthRate*(1-sensitivityDeathRate/birthRate));
% estimate resistance to one, two and three drugs
mutationResistanceOneDrug = detectionSize.*mutationFactor;
mutationResistanceTwoDrugs = detectionSize.*mutationFactor.^2;
mutationResistanceThreeDrugs = detectionSize.*mutationFactor.^3;

%% 
%check how tumour size at detection would affect resistance 
% test tumour detection sizes between 10^9 and 10^13 cells.
detectionSizeRange = logspace(9,13,100);
% Calculate the resistance factor for each tumour size.
detectionFactor = (mutationRate*log(detectionSizeRange/initialTumourSize)) ./(birthRate*(1-sensitivityDeathRate/birthRate));
% Estimate resistance to one, two and three drugs.
detectionResistanceOneDrug = detectionSizeRange.*detectionFactor;
detectionResistanceTwoDrugs = detectionSizeRange.*detectionFactor.^2;
detectionResistanceThreeDrugs = detectionSizeRange.*detectionFactor.^3;
figure('Name','Figure 4: Factors Affecting Drug Resistance', 'Position',[150 150 1100 450],'Color','w');

%% plot the mutation rate results

subplot(1,2,1);
plot( mutationRateRange,log10(mutationResistanceOneDrug),'LineWidth',1.8);

hold on;

plot( mutationRateRange,log10(mutationResistanceTwoDrugs),'--','LineWidth',1.8);
plot( mutationRateRange,log10(mutationResistanceThreeDrugs),'-.','LineWidth',1.8);
set(gca,'XScale','log');
xlabel('Mutation rate, \mu');
ylabel( 'Log_{10} resistant population at treatment start');
title('How Mutation Rate Affects Resistance');
legend('Resistance to 1 drug','Resistance to 2 drugs','Resistance to 3 drugs','Location','southeast');

grid on;
box on;

%% Plot the tumour size results

subplot(1,2,2);
plot(detectionSizeRange,log10(detectionResistanceOneDrug),'LineWidth',1.8);
hold on;

plot(detectionSizeRange,log10(detectionResistanceTwoDrugs),'--','LineWidth',1.8);
plot( detectionSizeRange,log10(detectionResistanceThreeDrugs), '-.','LineWidth',1.8);
set(gca,'XScale','log');
xlabel('Tumour size at detection, M');
ylabel( 'Log_{10} resistant population at treatment start');
title('How Tumour Size at Detection Affects Resistance');
legend('Resistance to 1 drug','Resistance to 2 drugs','Resistance to 3 drugs','Location','southeast');

grid on;
box on;

%%  Calculating the starting cell populations

% some resistant cells may already exist before treatment 
lowTurnoverDeathRate = 0.10;
netGrowthRate =birthRate-lowTurnoverDeathRate;
% estimation of the cells that are already resistant to Drug 1
initialR1 = detectionSize*mutationRate*log(detectionSize/initialTumourSize) / netGrowthRate;
initialR2 = initialR1;
% estimatation of the cells that are already resistant to both drugs
initialR12 = detectionSize*(mutationRate* log(detectionSize/initialTumourSize) /netGrowthRate)^2;
%  the starting populations are arranged in ode45 standard form 
initialPopulations = [
    detectionSize
    initialR1
    initialR2
    initialR12 ];

%  the starting values will be displayed in the command window
fprintf('\nINITIAL CANCER-CELL POPULATIONS\n');
fprintf('Sensitive cells, N = %.4e\n',initialPopulations(1));
fprintf('Drug 1-resistant cells, R1  = %.4e\n',initialPopulations(2));
fprintf('Drug 2-resistant cells, R2  = %.4e\n',initialPopulations(3));
fprintf('Double-resistant cells, R12 = %.4e\n', initialPopulations(4));

%%  setting the accuracy of the ode45 solver

solverOptions = odeset( 'RelTol',1e-8,'AbsTol',1e-10,'NonNegative',1:4);

%% simulate the different treatment levels

%%  simulate tumour growth without treatment

% both drug concentrations are set to zero
[timeControl,populationControl] = ode45( @(time,population)cancer_ode(time,population, birthRate, lowTurnoverDeathRate, mutationRate, maximumDrugEffect, 0,0,halfEffectDrug1, ...
    halfEffectDrug2), simulationTime,initialPopulations,solverOptions);

%%  simulate treatment with Drug 1 only
[timeMonotherapy,populationMonotherapy] = ode45( @(time,population)cancer_ode( time,population,birthRate,lowTurnoverDeathRate,mutationRate,maximumDrugEffect,drug1Monotherapy,0,halfEffectDrug1,halfEffectDrug2),simulationTime, ...
    initialPopulations, solverOptions);

%% simulate the lower-strength two-drug treatment

% both drugs are active, but Drug 2 is used at the lower value
[timeCombinationLow,populationCombinationLow] = ode45(@(time,population)cancer_ode(time,population,birthRate,lowTurnoverDeathRate, mutationRate,maximumDrugEffect, drug1Combination, ...
    drug2CombinationLow, halfEffectDrug1,halfEffectDrug2),simulationTime,initialPopulations, solverOptions);

%%  simulate the higher-strength two-drug treatment

% both drugs are active and Drug 2 is used at the higher value
[timeCombinationHigh,populationCombinationHigh] = ode45(@(time,population)cancer_ode(time, population,birthRate,lowTurnoverDeathRate,mutationRate,maximumDrugEffect,drug1Combination, drug2CombinationHigh,halfEffectDrug1,...
    halfEffectDrug2), simulationTime, initialPopulations, solverOptions);

%%  compare how the treatments affect the total tumour

% add the four cell populations together for each treatment
totalControl = sum(populationControl,2);
totalMonotherapy = sum(populationMonotherapy,2);
totalCombinationLow = sum(populationCombinationLow,2);
totalCombinationHigh = sum(populationCombinationHigh,2);
figure('Name','Figure 5: Comparing Treatment Strategies','Position',[200 150 760 520],'Color','w');
semilogy( timeControl,totalControl,'LineWidth',1.8);

hold on;

semilogy( timeMonotherapy,totalMonotherapy, '--','LineWidth',1.8);
semilogy( timeCombinationLow,totalCombinationLow,'-.', 'LineWidth',1.8);
semilogy(timeCombinationHigh,totalCombinationHigh, ':', 'LineWidth',2.2);
xlabel('Time since treatment began');
ylabel('Total number of cancer cells');
title('How Different Treatments Affect the Total Tumour');
legend( 'No treatment', 'Drug 1 treatment only','Lower two-drug treatment','Higher two-drug treatment','Location','best');

grid on;
box on;

%% 9. showing how the four cell populations change

figure('Name','Figure 6: Changes in the Cancer-Cell Populations','Position',[250 120 760 520], 'Color','w');
semilogy(timeCombinationHigh,max(populationCombinationHigh(:,1),1),'LineWidth',2);

hold on;

semilogy(timeCombinationHigh,max(populationCombinationHigh(:,2),1),'--','LineWidth',2);
semilogy(timeCombinationHigh,max(populationCombinationHigh(:,3),1),'-.','LineWidth',2);
semilogy(timeCombinationHigh,max(populationCombinationHigh(:,4),1),':', 'LineWidth',2.2);
xlabel('Time since treatment began');
ylabel('Number of cancer cells');
title('How the Four Cancer Cell Populations Change During Treatment');
legend('Sensitive cells, N','Drug 1-resistant cells, R_1','Drug 2-resistant cells, R_2','Double-resistant cells, R_{12}','Location','best');

grid on;
box on;

%% 10. Prepare the numerical results for the animation

% ode45 does not always return results at equally spaced times
% Interpolation is used so the animation can show values every two time units
animationPopulations = interp1(timeCombinationHigh,populationCombinationHigh,animationTime,'pchip');

% some small negative values may appear because of interpolation
% they are Replaced with zero because negative cell numbers are impossible
animationPopulations = max(animationPopulations,0);

% Separate each cell population to make the plotting section clearer
sensitiveCells = animationPopulations(:,1);
drug1ResistantCells = animationPopulations(:,2);
drug2ResistantCells = animationPopulations(:,3);
doubleResistantCells = animationPopulations(:,4);
% Add all resistant groups together.
totalResistantCells = drug1ResistantCells + drug2ResistantCells + doubleResistantCells;

% Calculate the total tumour size at every animation time
totalTumour = sensitiveCells + totalResistantCells;

%% 11. Create the animated cancer-response dashboard

animationFigure = figure('Name','Figure 7: Cancer-Cell Response to Treatment','Position',[50 70 1400 620],'Color','w');

% Divide the animation window into three panels
dashboardLayout = tiledlayout(animationFigure,1,3,'TileSpacing','compact','Padding','compact');
dashboardTitle = title(dashboardLayout,'How Cancer-Cell Populations Change During Treatment');
dashboardTitle.FontWeight = 'bold';
dashboardTitle.FontSize = 16;

%% Panel 1 show how the four cell populations change

populationAxes = nexttile( dashboardLayout, 1);
hold(populationAxes,'on');

% an empty animated line for each population
sensitiveLine = animatedline(populationAxes,'LineWidth',2.2,'DisplayName','Sensitive cells, N');
drug1ResistantLine = animatedline(populationAxes,'LineStyle','--','LineWidth',2,'DisplayName','Drug 1 resistant, R_1');
drug2ResistantLine = animatedline(populationAxes,'LineStyle','-.','LineWidth',2,'DisplayName','Drug 2 resistant, R_2');
doubleResistantLine = animatedline(populationAxes,'LineStyle',':','LineWidth',2.4,'DisplayName','Double resistant, R_{12}');

% Use a logarithmic scale because the populations differ greatly
set(populationAxes,'YScale','log');
xlabel(populationAxes,'Time since treatment began');
ylabel( populationAxes,'Number of cancer cells');
title(populationAxes,'Changes in the Four Cell Populations');
xlim(populationAxes,[startTime endTime]);

% Find suitable vertical limits for the logarithmic graph
positivePopulations = animationPopulations(animationPopulations > 0);
smallestPopulation = min(positivePopulations);
largestPopulation = max(animationPopulations(:));
lowerPopulationLimit = max(0.5*smallestPopulation,1);
upperPopulationLimit = 2*largestPopulation;
ylim( populationAxes,[lowerPopulationLimit upperPopulationLimit]);
legend( populationAxes,'Location','best');

grid(populationAxes,'on');
box(populationAxes,'on');

%% Panel 2: Show what the tumour is made up of

compositionAxes = nexttile(dashboardLayout,2);
% Calculate the starting percentage of each population.
initialPercentages = 100*animationPopulations(1,:) /sum(animationPopulations(1,:));
compositionBars = bar(compositionAxes,initialPercentages,0.65);
compositionAxes.XTick = 1:4;
compositionAxes.XTickLabel = {'N' 'R_1' 'R_2' 'R_{12}'};

ylabel(compositionAxes,'Percentage of total tumour (%)');
title( compositionAxes, 'What the Tumour Is Made Up Of');
ylim(compositionAxes,[0 108]);
grid(compositionAxes,'on');
box(compositionAxes,'on');

%% Panel 3: Show the shift from sensitive to resistant cells

phaseAxes = nexttile(dashboardLayout,3);
hold(phaseAxes,'on');
% Draw the full path faintly in the background.
plot(phaseAxes, max(sensitiveCells,1),max(totalResistantCells,1),':','LineWidth',1,'DisplayName','Complete trajectory');

% This line will grow as the animation moves forward.
phaseTrail = animatedline(phaseAxes,'LineWidth',2.4,'DisplayName','Current trajectory');

% This point marks the current state of the tumour.
phasePoint = plot(phaseAxes,  max(sensitiveCells(1),1), max(totalResistantCells(1),1), 'o',  'MarkerSize',9, 'MarkerFaceColor','auto', 'DisplayName','Current state');
set(phaseAxes,'XScale','log');
set(phaseAxes,'YScale','log');
xlabel(phaseAxes,'Sensitive cells, N(t)');
ylabel(phaseAxes,'Total resistant cells (R_1 + R_2 + R_{12})');
title( phaseAxes,'Shift from Sensitive to Resistant Cells');

phaseXMinimum = max(0.5*min(sensitiveCells),1);
phaseXMaximum = 2*max(sensitiveCells);
phaseYMinimum = max(0.5*min(totalResistantCells),1);
phaseYMaximum = 2*max(totalResistantCells);
xlim(phaseAxes,[phaseXMinimum phaseXMaximum]);
ylim(phaseAxes,[phaseYMinimum phaseYMaximum]);

legend(phaseAxes,'Location','best');
grid(phaseAxes,'on');
box(phaseAxes,'on');

%% 12. Prepare the animation video

if createVideo
    % Create the MP4 file and set its playback speed.
    videoObject = VideoWriter(videoFileName,'MPEG-4');videoObject.FrameRate = videoFrameRate;
    videoObject.Quality = 95;
    open(videoObject);
end

%% 13. Run the animation

for frameNumber = 1:numberOfFrames

    % get the current time being displayed
    currentTime = animationTime(frameNumber);
    % get all four populations at the current time
    currentPopulations = animationPopulations(frameNumber,:);
    % add the populations to find the current tumour size
    currentTotalTumour = sum(currentPopulations);
    % avoid dividing by zero if the tumour size becomes zero
    if currentTotalTumour <= 0
        currentTotalTumour = eps;
    end

    % calculate the percentage made up by each population
    currentPercentages = 100*currentPopulations/currentTotalTumour;
    % add the three resistant populations
    currentTotalResistance = currentPopulations(2) + currentPopulations(3) + currentPopulations(4);
    % find the resistant percentage of the whole tumour
    currentResistancePercentage = 100*currentTotalResistance/currentTotalTumour;

    %% update the graph showing the four populations

    addpoints(sensitiveLine,currentTime,max(currentPopulations(1),1));
    addpoints(drug1ResistantLine,currentTime,max(currentPopulations(2),1));
    addpoints(drug2ResistantLine, currentTime,max(currentPopulations(3),1));
    addpoints( doubleResistantLine,currentTime, max(currentPopulations(4),1));
    title( populationAxes, sprintf( 'Cancer-Cell Populations After %.1f Time Units',currentTime));

    %% update the bar chart showing the tumour composition

    compositionBars.YData = currentPercentages;
    % remove old labels before displaying the new percentages
    delete(findall(compositionAxes, 'Tag','PercentageLabel'));

    for populationNumber = 1:4
        labelHeight = ...
            min(currentPercentages(populationNumber)+2.5,105);
        text( compositionAxes, populationNumber,labelHeight,sprintf( '%.1f%%',currentPercentages(populationNumber)),'HorizontalAlignment','center','FontSize',9, 'Tag','PercentageLabel');
    end
    title(compositionAxes, sprintf(['Tumour Composition After %.1f Time Units\n' 'Resistant cells make up %.1f%% of the tumour'], currentTime,currentResistancePercentage));

    %% show the shift from sensitive cells to resistant cells
    currentSensitivePopulation = max(currentPopulations(1),1);
    currentResistantPopulation = max(currentTotalResistance,1);
    addpoints(phaseTrail, currentSensitivePopulation, currentResistantPopulation);
    phasePoint.XData = currentSensitivePopulation;
    phasePoint.YData = currentResistantPopulation;
    title(phaseAxes,sprintf(['Shift Towards Drug Resistance After %.1f Time Units\n' 'Resistant cells = %.1f%% of the tumour'], currentTime,currentResistancePercentage));
    %% update the main heading of the dashboard
    dashboardTitle.String = sprintf("Cancer-Cell Response to Treatment — Time = %.1f",currentTime);

    %% refresh the display so the animation moves forward
    drawnow;
    pause(animationPause);

    %% save this frame if an MP4 video is being created
    if createVideo
        videoFrame = getframe(animationFigure);
        writeVideo( videoObject, videoFrame);
    end

end

%% 14. Save and close the animation video
if createVideo
    close(videoObject);
    fprintf('\nAnimation saved successfully as:\n');
    fprintf('%s\n',videoFileName);
end
fprintf('\nAll simulations and visualisations are complete.\n');

%% Two-drug cancer-resistance model

function populationRates = cancer_ode(~, populations,birthRate,deathRate,mutationRate,maximumDrugEffect,drug1Concentration, drug2Concentration,halfEffectDrug1,halfEffectDrug2)

    %% Separate the four cell populations
    sensitiveCells = max(populations(1),0);
    drug1ResistantCells =max(populations(2),0);
    drug2ResistantCells = max(populations(3),0);
    doubleResistantCells = max(populations(4),0);

    %% Calculate how strongly each drug is acting
    % As the drug concentration increases  its effect gets closer to 1
    drug1Effect =drug1Concentration /(halfEffectDrug1+drug1Concentration);
    drug2Effect = drug2Concentration /(halfEffectDrug2+drug2Concentration);

    %% Find the rate of change of the sensitive cells

    % These cells can be killed by both drugs they have no developed resistance
    sensitiveCellRate =(birthRate - deathRate - maximumDrugEffect*drug1Effect - maximumDrugEffect*drug2Effect) * sensitiveCells;

    %% rate of change of cells resistant to Drug 1

    % Drug 1 doesn't affect these cells but Drug 2 can still killthem Sensitive cells can also mutate and join 
    drug1ResistantRate = (birthRate - deathRate - maximumDrugEffect*drug2Effect) * drug1ResistantCells + mutationRate*sensitiveCells;

    %%  rate of change of cells resistant to Drug 2
    % Drug 2 no longer affects these cells but Drug 1 can still killthem
    % Sensitive cells can also mutate and join
    drug2ResistantRate = (birthRate - deathRate - maximumDrugEffect*drug1Effect)* drug2ResistantCells + mutationRate*sensitiveCells;

    %% Find the rate of change of cells resistant to both drugs
    doubleResistantRate = (birthRate-deathRate)* doubleResistantCells+ mutationRate*drug1ResistantCells + mutationRate*drug2ResistantCells;

    %% all four rates back to ode45
    populationRates = [
        sensitiveCellRate
        drug1ResistantRate
        drug2ResistantRate
        doubleResistantRate
    ];

end