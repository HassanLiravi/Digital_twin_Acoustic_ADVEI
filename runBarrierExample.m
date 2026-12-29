%RUNBARRIEREXAMPLE Sound field behind a 3D barrier on the ground.
%   Computes the sound pressure level (SPL) along a receiver line for a
%   rigid and a sound-absorbing barrier with the singular boundary method.

clear; clc; close all

%% Parameters
% Barrier [m]
thickness = 0.05;
width = 0.6;
height = 1.5;
spacing = 0.05;                  % distance between mesh points
barrierAbsorption = 0.3;          % absorption coefficient, 0 < value <= 1

% Medium (air)
medium.rho = 1.21;                % density [kg/m^3]
medium.c = 343;                   % speed of sound [m/s]
medium.zeta = 0;                  % damping ratio [-]

% Point source
frequencies = 400;                % [Hz], scalar or vector
source = [-2, 0, 0.5];            % position [m]
strength = 1;                     % monopole strength

% Pressure reflection coefficient of the ground for the incident field
groundReflectionBarrier = 1;                % at the barrier surface
groundReflectionReceivers = sqrt(1 - 0.3);  % at the receivers

% Receiver line [m]: 'x', 'y' or 'z'
receiverLine = 'x';
numReceivers = 100;

pRef = 20e-6;                     % reference pressure [Pa]

%% Geometry
mesh = createBarrierMesh(thickness, width, height, spacing);
fprintf('Number of mesh points: %d\n', size(mesh.points, 1));

switch receiverLine
    case 'x'
        linePosition = linspace(0.1, 4, numReceivers)';
        receivers = [linePosition, zeros(numReceivers, 1), 0.75*ones(numReceivers, 1)];
    case 'y'
        linePosition = linspace(-2, 2, numReceivers)';
        receivers = [2*ones(numReceivers, 1), linePosition, 0.5*ones(numReceivers, 1)];
    case 'z'
        linePosition = linspace(0.1, 4, numReceivers)';
        receivers = [2*ones(numReceivers, 1), zeros(numReceivers, 1), linePosition];
    otherwise
        error('Unknown receiver line: %s', receiverLine);
end

figure
scatter3(mesh.points(:, 1), mesh.points(:, 2), mesh.points(:, 3), '.')
hold on
scatter3(source(1), source(2), source(3), 'or', 'filled')
scatter3(receivers(:, 1), receivers(:, 2), receivers(:, 3), 'og', 'filled')
axis equal
grid on
xlabel('x (m)'); ylabel('y (m)'); zlabel('z (m)')
legend('Barrier', 'Source', 'Receivers')

%% Incident field
omega = 2*pi*frequencies;
k = omega/medium.c;

pIncReceivers = pointSourceHalfSpace(receivers, source, k, strength, ...
    groundReflectionReceivers);
[pIncBarrier, dpdnIncBarrier] = pointSourceHalfSpace(mesh.points, source, k, ...
    strength, groundReflectionBarrier, mesh.normals);

%% SBM solution
reflection = sqrt(1 - barrierAbsorption);
opts.impedance = medium.rho*medium.c * (1 + reflection)/(1 - reflection);

tic
[pRigid, pRobin] = solveSbmHalfSpace(omega, medium, mesh, pIncBarrier, ...
    dpdnIncBarrier, receivers, opts);
toc

pTotalRigid = pIncReceivers - pRigid;
pTotalRobin = pIncReceivers - pRobin;

%% Sound pressure level
splRigid = 20*log(abs(pTotalRigid)/pRef);
splRobin = 20*log(abs(pTotalRobin)/pRef);

for iFreq = 1:numel(frequencies)
    figure
    plot(linePosition, splRigid(:, iFreq), '-r', ...
         linePosition, splRobin(:, iFreq), '--k')
    grid on
    xlabel(sprintf('Receiver position along %s-axis (m)', receiverLine))
    ylabel('SPL')
    title(sprintf('%g Hz', frequencies(iFreq)))
    legend('Rigid barrier', sprintf('Absorbing barrier (%g)', barrierAbsorption))
end
