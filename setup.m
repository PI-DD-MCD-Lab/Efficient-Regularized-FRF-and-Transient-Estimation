function setup()
%SETUP Add only the curated implementation to the MATLAB path.
root = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root, 'src')));
end
