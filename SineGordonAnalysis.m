%% Sine-Gordon Analysis

% Code Index:
% [17] 1. Parameters
% [46] 2. Initial and Boundary Conditions
% [77] 3. Solve the Sine-Gordon Equation
% [85] 4. Topological Charge and Energy Calculations
% [105] 5. Plot Solution Snapshots and Create Video Animations
% [125] Function 1: SineGordonSolver
% [149] Function 2: ChargeEnergyCalculate
% [172] Function 3: SineGordonPlot

clear;
close all;
clc;

%% 1. Parameters

% Spatial Grid
L = 20;
Nx = 601;
x = linspace(-L,L,Nx)';
dx = 2*L/(Nx-1);

% Time Grid
t_final = 20;
Nt = 601;
t = linspace(0,t_final,Nt);

% Left Kink/Anti-kink Initial Position and Velocity
a = -5;
v1 = 0.5;
gamma1 = 1/sqrt(1-v1^2);

% Right Kink/Anti-kink Initial Position and Velocity
b = 5;
v2 = -0.5;
gamma2 = 1/sqrt(1-v2^2);

% Maximum velocity for repeated collisions
% v1 = -v2 = 0.01345

% Sets the options for ode45
options = odeset('RelTol',1e-10,'AbsTol',1e-10,'MaxStep',0.05);

%% 2. Initial and Boundary Conditions

% Exponents
zleft = gamma1*(x-a);
zright = gamma2*(x-b);

% Kink/Anti-kink Expressions
leftkink = 4*atan(exp(zleft));
rightkink = 4*atan(exp(zright));
rightantikink = 4*atan(exp(-zright));

% Sech expressions for Time Derivatives
sechleft = sech(zleft);
sechright = sech(zright);

% Kink-Antikink Initial Conditions
phi0_KA = leftkink + rightantikink - 2*pi;
phi0_t_KA = -2*gamma1*v1*sechleft + 2*gamma2*v2*sechright;

% Kink-Antikink Boundary Conditions
phi0_KA([1 end]) = 0;
phi0_t_KA([1 end]) = 0;

% Kink-Kink Initial Conditions
phi0_KK = leftkink + rightkink;
phi0_t_KK = -2*gamma1*v1*sechleft - 2*gamma2*v2*sechright;

% Kink-Kink Boundary Conditions
phi0_KK([1 end]) = [0 4*pi];
phi0_t_KK([1 end]) = 0;

%% 3. Solve the Sine-Gordon Equation

% Kink-Antikink Interaction
[time_KA,phi_KA,phi_t_KA] = SineGordonSolver(x,dx,t,phi0_KA,phi0_t_KA,options);

% Kink-Kink Interaction
[time_KK,phi_KK,phi_t_KK] = SineGordonSolver(x,dx,t,phi0_KK,phi0_t_KK,options);

%% 4. Topological Charge and Energy Calculations

% Kink-Antikink Interaction
[charge_KA,energy_KA] = ChargeEnergyCalculate(x,phi_KA,phi_t_KA);

fprintf('\nKink-Antikink Interaction\n');
fprintf('Topological Charge: %.2f\n',charge_KA);
fprintf('Initial Energy: %.6f\n',energy_KA(1));
fprintf('Final Energy: %.6f\n',energy_KA(end));
fprintf('Energy Change: %.6f\n',energy_KA(end)-energy_KA(1));

% Kink-Kink Interaction
[charge_KK,energy_KK] = ChargeEnergyCalculate(x,phi_KK,phi_t_KK);

fprintf('\nKink-Kink Interaction\n');
fprintf('Topological Charge: %.2f\n',charge_KK);
fprintf('Initial Energy: %.6f\n',energy_KK(1));
fprintf('Final Energy: %.6f\n',energy_KK(end));
fprintf('Energy Change: %.6f\n',energy_KK(end)-energy_KK(1));

%% 5. Plot Solution Snapshots and Create Video Animations

% Creates an output folder
OutputFolder = fullfile(pwd, 'SineGordon_Output');

% Check if the folder already exists before creating it
if ~exist(OutputFolder, 'dir')
    mkdir(OutputFolder);
end

% Snapshot times for the plots
SnapshotTimes_KA = [0 5 10 15];
SnapshotTimes_KK = [0 5 10 15];

%Kink-Antikink Plot and Animation
SineGordonPlot(x,time_KA,phi_KA,charge_KA,energy_KA,'Kink-Antikink',[-2*pi-1 2*pi+1],[0 2*pi],SnapshotTimes_KA,OutputFolder);

%Kink-Kink Plot and Animation
SineGordonPlot(x,time_KK,phi_KK,charge_KK,energy_KK,'Kink-Kink',[-1 4*pi+1],[0 2*pi 4*pi],SnapshotTimes_KK,OutputFolder);

%% Function 1: SineGordonSolver

function [time,phi,phi_t] = SineGordonSolver(x,dx,t,phi0,phi0_t,options)

    % Combines initial phi and phi_t into one vector
    InitialConditions = [phi0;phi0_t];

    % Defines the ODE system using Method of Lines
    N = length(x);
    F = @(y) [y(N+1:2*N);
        [0;
        (y(1:N-2)-2*y(2:N-1)+y(3:N))/dx^2 - sin(y(2:N-1));
        0]
    ];

    % Solves the system using ODE45
    [time,Y] = ode45(@(t,y) F(y),t,InitialConditions,options);

    % Separates the solution vector into the different components
    phi = Y(:,1:N);
    phi_t = Y(:,N+1:2*N);

end

%% Function 2: ChargeEnergyCalculate

function [charge,energy] = ChargeEnergyCalculate(x,phi,phi_t)

    % Calculates Topological Charge
    charge = (phi(1,end)-phi(1,1))/(2*pi);

    % Calculates Spatial Derivative
    dx = x(2)-x(1);
    phi_x = zeros(size(phi));

    phi_x(:,2:end-1) = (phi(:,3:end)-phi(:,1:end-2))/(2*dx);
    phi_x(:,1) = (phi(:,2)-phi(:,1))/dx;
    phi_x(:,end) = (phi(:,end)-phi(:,end-1))/dx;

    % Calculates Energy Density
    EnergyDensity = 0.5*phi_t.^2 + 0.5*phi_x.^2 + 1-cos(phi);

    % Numerically Integrates Energy Density using Trapezium rule
    energy = trapz(x',EnergyDensity,2);

end

%% Function 3: SineGordonPlot

function SineGordonPlot(x,time,phi,charge,energy,TitleName,ylimits,VacuumLevels,SnapshotTimes,OutputFolder)

    % A: Plotting the Solution Snapshots

    % Creates the 2 by 2 tiled figure
    figure('Color','w');
    tiledlayout(2,2);

    % Plots each snapshot
    for snapshot = 1:length(SnapshotTimes)

        % Selects the next tile in the figure
        nexttile;

        % Finds the index of the closest recorded time to each snapshot
        [~,index] = min(abs(time-SnapshotTimes(snapshot)));

        % Plots the solution
        plot(x,phi(index,:),'b','LineWidth',2);
        hold on;

        % Plots the vacuum levels
        for level = VacuumLevels
            yline(level,'k:','LineWidth',1.5);
        end
        hold off;

        % Sets the axis limits
        xlim([x(1) x(end)]);
        ylim(ylimits);
        set(gca,'FontSize',10);

        % Sets the axis labels
        xlabel('Position x', 'FontSize',15);
        ylabel('\phi(x,t)', 'FontSize',15);

        % Adds grid lines to the plot
        grid on;

        % Adds a title for each snapshot of the time, energy, and charge
        title(sprintf('t = %.2f, E = %.5f, Q = %.2f',time(index),energy(index),charge),'FontSize',15);

    end

    % Adds an overall title to the figure
    sgtitle(TitleName,'FontSize',25);

    % Saves (and closes) the figure
    saveas(gcf,fullfile(OutputFolder,[TitleName '_Snapshots.png']));
    %close(gcf);

    % B: Creating the Video Animation

    % Sets the Animation Settings
    FrameSkip = 3;
    FrameRate = 30;

    % Creates a new figure
    Figure = figure('Color','w');

    % Plots the initial solution values
    Plot = plot(x,phi(1,:),'b','Linewidth',2);
    hold on;

    % Plots the vacuum levels
    for level = VacuumLevels
        yline(level,'k:','LineWidth',1.5);
    end
    hold off;

    % Sets the axis limits
    xlim([x(1) x(end)]);
    ylim(ylimits);
    set(gca,'FontSize',15);

    % Sets the axis labels
    xlabel('Position x','FontSize',20);
    ylabel('\phi(x,t)','FontSize',20);

    % Adds grid lines to the plot
    grid on;

    % Creates and opens the video file
    Video = VideoWriter(fullfile(OutputFolder,[TitleName '_Animation.mp4']),'MPEG-4');
    Video.FrameRate = FrameRate;
    open(Video);

    % Selects the time indices for the video
    FrameIndices = 1:FrameSkip:length(time);

    % Ensures the final time is included
    if FrameIndices(end) ~= length(time)
        FrameIndices(end+1) = length(time);
    end

    % Creates the animation
    for j = FrameIndices

        % Updates the solution plot and title
        set(Plot,'YData',phi(j,:));
        title(sprintf('%s: t = %.2f, E = %.5f, Q = %.2f', TitleName,time(j),energy(j),charge),'FontSize',20);

        % Updates the figure and captures the frame
        drawnow;
        Frame = getframe(Figure);

        % Adds the frame to the video
        writeVideo(Video,Frame);

    end

    % Closes the video file and the figure
    %close(Video);
    %close(Figure);

end