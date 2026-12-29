function [pRigid, pRobin] = solveSbmHalfSpace(omega, medium, mesh, pInc, dpdnInc, receivers, opts)
%SOLVESBMHALFSPACE 3D acoustic singular boundary method (SBM) in a half-space.
%
%   [pRigid, pRobin] = solveSbmHalfSpace(omega, medium, mesh, pInc, ...
%                                        dpdnInc, receivers, opts)
%
%   Solves the exterior Helmholtz problem for an obstacle above a rigid
%   ground plane (z = 0). The ground is modelled with image sources. The
%   linear systems are solved with GMRES and the matrices are never stored:
%   each matrix-vector product is evaluated in blocks of source points.
%
%   The time convention is exp(-i*omega*t). The total pressure at the
%   receivers is the incident pressure minus the returned pressure.
%
%   Inputs
%     omega      Angular frequencies [rad/s], NF values
%     medium     Struct: rho [kg/m^3], c [m/s], zeta (damping ratio) [-]
%     mesh       Struct: points (N x 3), normals (N x 3, unit, pointing INTO
%                the obstacle), areas (N x 1), totalArea (scalar)
%     pInc       Incident pressure at the mesh points, N x NF
%     dpdnInc    Normal derivative of the incident pressure, N x NF
%     receivers  Receiver coordinates, NR x 3
%     opts       Struct, all fields optional:
%                  impedance  surface impedance [Pa.s/m]; [] = rigid only
%                  blockSize  source points per block (default 500)
%                  tol        GMRES relative tolerance (default 1e-6)
%                  maxIter    maximum GMRES iterations (default 200)
%
%   Outputs
%     pRigid     Pressure for a rigid surface (Neumann condition), NR x NF
%     pRobin     Pressure for an impedance surface (Robin condition),
%                NR x NF; [] if no impedance is given

if nargin < 7
    opts = struct();
end
opts = applyDefaults(opts);
hasImpedance = ~isempty(opts.impedance);

numFreq = numel(omega);
numReceivers = size(receivers, 1);

pRigid = zeros(numReceivers, numFreq);
pRobin = [];
if hasImpedance
    pRobin = zeros(numReceivers, numFreq);
end

[oifPotential, oifFlux] = laplaceOriginIntensityFactors(mesh, opts.blockSize);

for iFreq = 1:numFreq
    w = omega(iFreq);
    k = w / (medium.c * (1 + 2i*medium.zeta));   % damped wavenumber

    % Diagonal terms: Laplace origin intensity factors, plus the limit of
    % the Helmholtz-minus-Laplace kernel for the potential
    diagG = oifPotential + 1i*(w/medium.c)/(4*pi);
    diagH = oifFlux;

    % Rigid surface: H*alpha = dp/dn
    rigidOperator = @(x) applyBoundaryOperator(x, mesh, k, diagG, diagH, 0, 1, opts.blockSize);
    alpha = solveGmres(rigidOperator, dpdnInc(:, iFreq), opts, 'rigid', w);
    pRigid(:, iFreq) = evaluatePressure(receivers, mesh.points, k, alpha, opts.blockSize);

    % Impedance surface: (G - beta*H)*alpha = p - beta*dp/dn
    if hasImpedance
        beta = opts.impedance / (1i*medium.rho*w);
        robinOperator = @(x) applyBoundaryOperator(x, mesh, k, diagG, diagH, 1, -beta, opts.blockSize);
        rhs = pInc(:, iFreq) - beta*dpdnInc(:, iFreq);
        alpha = solveGmres(robinOperator, rhs, opts, 'Robin', w);
        pRobin(:, iFreq) = evaluatePressure(receivers, mesh.points, k, alpha, opts.blockSize);
    end
end
end

% -------------------------------------------------------------------------
function opts = applyDefaults(opts)
%APPLYDEFAULTS Fill in the missing solver options.
defaults = struct('impedance', [], 'blockSize', 500, 'tol', 1e-6, 'maxIter', 200);
names = fieldnames(defaults);
for i = 1:numel(names)
    if ~isfield(opts, names{i})
        opts.(names{i}) = defaults.(names{i});
    end
end
end

% -------------------------------------------------------------------------
function x = solveGmres(operator, rhs, opts, label, w)
%SOLVEGMRES Unrestarted GMRES with a warning if it does not converge.
[x, flag, relres] = gmres(operator, rhs, [], opts.tol, opts.maxIter);
if flag ~= 0
    warning('solveSbmHalfSpace:noConvergence', ...
        'GMRES (%s) did not converge at %.1f Hz: relative residual %.2e.', ...
        label, w/(2*pi), relres);
end
end

% -------------------------------------------------------------------------
function [oifPotential, oifFlux] = laplaceOriginIntensityFactors(mesh, blockSize)
%LAPLACEORIGININTENSITYFACTORS Origin intensity factors (OIFs) that replace
%   the singular diagonal terms of the Laplace kernels (exterior problem).
numPoints = size(mesh.points, 1);
areas = mesh.areas(:);

% Potential kernel: empirical formula
oifPotential = 1/(4*pi) * (pi^4./(25*sqrt(areas)) + log(pi)^2/mesh.totalArea);

% Flux kernel: subtraction and adding-back technique
fluxSum = zeros(numPoints, 1);
for first = 1:blockSize:numPoints
    block = first:min(first + blockSize - 1, numPoints);
    [r, drdn] = distances(mesh.points, mesh.points(block, :), mesh.normals);
    flux = -drdn ./ (4*pi*r.^2);
    flux(r == 0) = 0;
    fluxSum(block) = sum(flux .* areas, 1).';
end
oifFlux = (1 - fluxSum) ./ areas;
end

% -------------------------------------------------------------------------
function y = applyBoundaryOperator(x, mesh, k, diagG, diagH, coeffG, coeffH, blockSize)
%APPLYBOUNDARYOPERATOR Compute y = (coeffG*G + coeffH*H)*x, where G and H
%   are the half-space pressure and flux matrices at the mesh points.
numPoints = size(mesh.points, 1);
images = mirrorInGround(mesh.points);
diagonal = coeffG*diagG + coeffH*diagH;

y = zeros(numPoints, 1);
for first = 1:blockSize:numPoints
    block = first:min(first + blockSize - 1, numPoints);
    A = boundaryKernel(mesh.points(block, :)) + boundaryKernel(images(block, :));
    y = y + A*x(block);
end

    function K = boundaryKernel(sources)
        [r, drdn] = distances(mesh.points, sources, mesh.normals);
        G = exp(1i*k*r) ./ (4*pi*r);
        K = coeffH * (1i*k - 1./r) .* G .* drdn;
        if coeffG ~= 0
            K = K + coeffG*G;
        end
        % Points on the ground also coincide with their own image source
        [~, col] = find(r == 0);
        K(r == 0) = diagonal(block(col));
    end
end

% -------------------------------------------------------------------------
function p = evaluatePressure(receivers, sources, k, alpha, blockSize)
%EVALUATEPRESSURE Pressure at the receivers from real and image sources.
numSources = size(sources, 1);
images = mirrorInGround(sources);

p = zeros(size(receivers, 1), 1);
for first = 1:blockSize:numSources
    block = first:min(first + blockSize - 1, numSources);
    r = distances(receivers, sources(block, :));
    rImage = distances(receivers, images(block, :));
    G = exp(1i*k*r)./(4*pi*r) + exp(1i*k*rImage)./(4*pi*rImage);
    p = p + G*alpha(block);
end
end

% -------------------------------------------------------------------------
function [r, drdn] = distances(points, sources, normals)
%DISTANCES Point-to-source distances and, optionally, their derivatives
%   along the normals at the points (NaN where a point and source coincide).
dx = points(:, 1) - sources(:, 1).';
dy = points(:, 2) - sources(:, 2).';
dz = points(:, 3) - sources(:, 3).';
r = sqrt(dx.^2 + dy.^2 + dz.^2);
if nargout > 1
    drdn = (dx.*normals(:, 1) + dy.*normals(:, 2) + dz.*normals(:, 3)) ./ r;
end
end

% -------------------------------------------------------------------------
function images = mirrorInGround(points)
%MIRRORINGROUND Mirror the points in the ground plane z = 0.
images = points .* [1, 1, -1];
end
