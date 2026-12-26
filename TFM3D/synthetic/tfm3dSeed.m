function tfm3dSeed(k)
%TFM3DSEED  Repeatable random numbers in MATLAB and Octave (values differ between them).
if exist('OCTAVE_VERSION','builtin'), rand('twister',k); randn('twister',k); else, rng(k,'twister'); end
end
