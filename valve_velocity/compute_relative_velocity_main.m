%% compute_relative_velocity_main.m
% Compute the mitral boundary-motion term Q_MV.
%
% Input:
%   ./smoothed_lambda_0p15_passes_2/t_1.stl ... t_30.stl
%   ./valve_velocity/MVt.dat
%
% Output:
%   ./diagnostics/vrel.mat
%
% Notes:
%   Q_MV is computed from the STL sequence and the mitral boundary triangle
%   indices. It is aligned with the STL phases and must not be temporally
%   shifted.

clear;
clc;

%% ------------------------------------------------------------------------
%  Resolve project folders
% -------------------------------------------------------------------------

thisScript = mfilename('fullpath');
valveFolder = fileparts(thisScript);
projectFolder = fileparts(valveFolder);

physCompRegFolder = fullfile(projectFolder, 'PhysCompReg');

if ~isfolder(physCompRegFolder)
    error('PhysCompReg folder not found: %s', physCompRegFolder);
end

addpath(physCompRegFolder);

%% ------------------------------------------------------------------------
%  Parameters
% -------------------------------------------------------------------------

Np = 30;
T = 0.6;   % Cardiac period [s], 100 bpm

meshFolder = fullfile(projectFolder, 'smoothed_lambda_0p15_passes_2');
diagFolder = fullfile(projectFolder, 'diagnostics');

if ~isfolder(meshFolder)
    error('Smoothed STL folder not found: %s', meshFolder);
end

if ~exist(diagFolder, 'dir')
    mkdir(diagFolder);
end

%% ------------------------------------------------------------------------
%  Boundary triangle-index file
% -------------------------------------------------------------------------

boundaryFiles = struct();
boundaryFiles.MV = fullfile(valveFolder, 'MVt.dat');

if ~isfile(boundaryFiles.MV)
    error('Mitral boundary triangle-index file not found: %s', boundaryFiles.MV);
end

%% ------------------------------------------------------------------------
%  Compute boundary-motion term
% -------------------------------------------------------------------------

Qterms = relativeVelocity(meshFolder, boundaryFiles, Np, T);

if ~isfield(Qterms, 'MV')
    error('relativeVelocity did not return Qterms.MV.');
end

%% ------------------------------------------------------------------------
%  Save output
% -------------------------------------------------------------------------

vrelFile = fullfile(diagFolder, 'vrel.mat');

save(vrelFile, ...
    'Qterms', 'T', 'Np', 'meshFolder', 'boundaryFiles', ...
    'projectFolder', 'valveFolder');

fprintf('\nValve boundary-motion term saved to:\n%s\n', vrelFile);
fprintf('Q_MV RMS = %.6e mL/s\n', sqrt(mean(Qterms.MV(:).^2)));