function tests = test_radia_mex_state_space
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
setupRadiaMexTest(testCase, false);
end

function testNativeSimulinkStateSpaceHandle(testCase)
% Guards: Native Simulink State Space Handle.
before = radia.apiInfo();
A = [1, 0.1; 0, 1];
B = [0; 0.1];
C = [1, 0];
D = 0;
x0 = [2; 0];
[next, expected] = numpyStateSpace(A, B, C, D, x0, 3);
handle = radia.internal.callMex( ...
    'simulink.state_space.create', A, B, C, D, x0);
cleanup = onCleanup(@() destroyNativeStateSpace(handle));
info = radia.internal.callMex('simulink.state_space.info', handle);
verifyEqual(testCase, info.state_size, 2);
verifyEqual(testCase, info.input_size, 1);
verifyEqual(testCase, info.output_size, 1);
verifyEqual(testCase, radia.internal.callMex( ...
    'simulink.state_space.output', handle, 3), expected, "AbsTol", 1e-12);
verifyEqual(testCase, radia.internal.callMex( ...
    'simulink.state_space.output', handle, 3), expected, "AbsTol", 1e-12);
info = radia.internal.callMex('simulink.state_space.info', handle);
verifyEqual(testCase, info.step_count, 0);
radia.internal.callMex('simulink.state_space.update', handle, 3);
snapshot = radia.internal.callMex('simulink.state_space.snapshot', handle);
verifyEqual(testCase, snapshot.state, next, "AbsTol", 1e-12);
verifyEqual(testCase, snapshot.step_count, 1);
radia.internal.callMex('simulink.state_space.update', handle, 0);
radia.internal.callMex('simulink.state_space.restore', handle, snapshot);
restored = radia.internal.callMex('simulink.state_space.snapshot', handle);
verifyEqual(testCase, restored.state, snapshot.state, "AbsTol", 0);
verifyEqual(testCase, restored.step_count, snapshot.step_count, "AbsTol", 0);
radia.internal.callMex('simulink.state_space.reset', handle);
verifyEqual(testCase, radia.internal.callMex( ...
    'simulink.state_space.step', handle, 0), 2, "AbsTol", 1e-12);
clear cleanup
destroyNativeStateSpace(handle);
after = radia.apiInfo();
verifyEqual(testCase, after.handle_count, before.handle_count);
end

function destroyNativeStateSpace(handle)
try
    radia.internal.callMex('simulink.state_space.destroy', handle);
catch
end
end

function testNativePeriodicMotorAngleFamilyHandle(testCase)
% Guards: Native Periodic Motor Angle Family Handle.
before = radia.apiInfo();
grid = [0; pi];
period = 2*pi;
A = reshape([1.0, 0.5], 1, 1, 2);
B = reshape([1.0, 3.0], 1, 1, 2);
C = reshape([1.0, 3.0], 1, 1, 2);
D = zeros(1, 1, 2);
Q = reshape([2.0, 4.0], 1, 1, 2);
R = reshape([1.0, 2.0], 1, 1, 2);
S = reshape([0.0, 2.0], 1, 1, 2);
[next, expectedFirst] = numpyPeriodicFixture(grid, period, A, B, C, D, Q, R, S, 2, 3, pi/2);
[~, expectedSecond] = numpyPeriodicFixture(grid, period, A, B, C, D, Q, R, S, next, 3, pi/2);
handle = radia.internal.callMex( ...
    'simulink.state_space.create', grid, period, A, B, C, D, Q, R, S, 2.0);
cleanup = onCleanup(@() destroyNativeStateSpace(handle));

info = radia.internal.callMex('simulink.state_space.info', handle);
verifyEqual(testCase, string(info.model_kind), "periodic_angle_family");
verifyEqual(testCase, info.snapshot_count, 2);
verifyEqual(testCase, info.state_size, 1);
verifyEqual(testCase, info.input_size, 1);
verifyEqual(testCase, info.linear_output_size, 1);
verifyEqual(testCase, info.output_size, 2);
verifyEqual(testCase, info.period, period, "AbsTol", 0);

first = radia.internal.callMex( ...
    'simulink.state_space.output', handle, pi/2, 3.0);
verifyEqual(testCase, first, expectedFirst, "AbsTol", 1e-12);
repeated = radia.internal.callMex( ...
    'simulink.state_space.output', handle, pi/2, 3.0);
verifyEqual(testCase, repeated, first, "AbsTol", 0);
info = radia.internal.callMex('simulink.state_space.info', handle);
verifyEqual(testCase, info.step_count, 0);

radia.internal.callMex( ...
    'simulink.state_space.update', handle, pi/2, 3.0);
snapshot = radia.internal.callMex('simulink.state_space.snapshot', handle);
verifyEqual(testCase, snapshot.state, next, "AbsTol", 1e-12);
verifyEqual(testCase, snapshot.step_count, 1);
second = radia.internal.callMex( ...
    'simulink.state_space.output', handle, pi/2, 3.0);
verifyEqual(testCase, second, expectedSecond, "AbsTol", 1e-12);
info = radia.internal.callMex('simulink.state_space.info', handle);
verifyEqual(testCase, info.step_count, 1);
verifyEqual(testCase, info.last_coordinate, pi/2, "AbsTol", 1e-12);

radia.internal.callMex( ...
    'simulink.state_space.update', handle, pi/2, 3.0);
radia.internal.callMex('simulink.state_space.restore', handle, snapshot);
verifyEqual(testCase, radia.internal.callMex( ...
    'simulink.state_space.output', handle, pi/2, 3.0), ...
    second, "AbsTol", 0);

radia.internal.callMex('simulink.state_space.reset', handle);
wrapped = radia.internal.callMex( ...
    'simulink.state_space.step', handle, 2*pi + pi/2, 3.0);
verifyEqual(testCase, wrapped, first, "AbsTol", 1e-12);
clear cleanup
destroyNativeStateSpace(handle);
after = radia.apiInfo();
verifyEqual(testCase, after.handle_count, before.handle_count);
end

function [next, output] = numpyStateSpace(A, B, C, D, x, u)
% The NumPy oracle uses matrix products independently of the native stepper.
code = [
    "import numpy as np"
    "a, b, c, d, x, u = (np.asarray(v) for v in (a, b, c, d, x, u))"
    "next_state = (a.reshape(x.size, x.size) @ x.ravel() + b.reshape(x.size, u.size) @ u.ravel())"
    "output = c.reshape(-1, x.size) @ x.ravel() + d.reshape(-1, u.size) @ u.ravel()"
    ];
[nextPy, outputPy] = pyrun(code, ["next_state", "output"], ...
    a=A, b=B, c=C, d=D, x=x, u=u);
next = reshape(double(nextPy), [], 1);
output = reshape(double(outputPy), [], 1);
end

function [next, output] = numpyPeriodicFixture(grid, period, A, B, C, D, Q, R, S, x, u, angle)
% This fixture has one state and input, with scalar tables over angle.
code = [
    "import numpy as np"
    "grid = np.asarray(grid).ravel()"
    "tables = (a, b, c, d, q, r, s)"
    "ai, bi, ci, di, qi, ri, si = (np.interp(angle, grid, np.asarray(t).ravel(), period=period) for t in tables)"
    "next_state = float(ai*x + bi*u)"
    "output = np.array([ci*x + di*u, 0.5*qi*x*x + ri*x*u + 0.5*si*u*u])"
    ];
[next, outputPy] = pyrun(code, ["next_state", "output"], grid=grid, ...
    period=period, a=A(:), b=B(:), c=C(:), d=D(:), q=Q(:), r=R(:), s=S(:), ...
    x=x, u=u, angle=angle);
next = double(next);
output = reshape(double(outputPy), [], 1);
end
