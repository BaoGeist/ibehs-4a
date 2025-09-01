%%
% Define poles for 3 different second-order systems
% Format: s = real ± imag*i

% System 1
p1_1 = -1 + 2i;
p1_2 = -1 - 2i;

% System 2
p2_1 = -2 + 0i;
p2_2 = -2 - 0i;

% System 3
p3_1 = -0.5 + 0i;
p3_2 = -5 - 0i;

% Create transfer functions: G(s) = 1 / ((s - p1)(s - p2))
sys1 = zpk([], [p1_1 p1_2], 1);
sys2 = zpk([], [p2_1 p2_2], 1);
sys3 = zpk([], [p3_1 p3_2], 1);

% Force DC gain = 1 for all
% sys1 = zpk([], [p1_1 p1_2], 1 / (p1_1 * p1_2));
% sys2 = zpk([], [p2_1 p2_2], 1 / (p2_1 * p2_2));
% sys3 = zpk([], [p3_1 p3_2], 1 / (p3_1 * p3_2));

% Plot step responses
figure;
step(sys1, 'b', sys2, 'r--', sys3, 'g-.', 100);
legend('Poles at 1', 'Poles at 2', 'Poles at 3');
title('Step Responses of 2nd Order Systems with Different Poles');
xlabel('Time (s)');
ylabel('Response');
grid on;


%%
% Define transfer function
% syms s t
% 
% % Transfer function: 12.5 / [s * (6e-5*s^2 + 0.02*s + 0.8)]
% num = 12.5;
% den = s * (6e-5*s^2 + 0.02*s + 0.8);

num = 2.5;
den = [6e-5, 0.02, 0.8];  % s*(6e-5*s^2 + 0.02*s + 0.8)
sys = tf(num, den);

% Time vector
t = linspace(0, 0.5, 1000);  % Time from 0 to 0.5 sec

% System step response
[y_sys, t_out] = step(5 * sys, t);

% --- Your Custom Response (Define it here) ---
% For example: let's say you want to plot theta(t) = 0.5 * sin(10*t) .* exp(-2*t)
y_custom = 15.625 + 3*exp(-287 * t) - 18.7*exp(-47 * t);

% --- Plot both responses ---
figure;
plot(t_out, y_sys, 'b-', 'LineWidth', 2); hold on;
plot(t, y_custom, 'r--', 'LineWidth', 2);
grid on;
title('System Step Response vs. Custom Response');
xlabel('Time (s)');
ylabel('\theta(t)');
legend('System Step Response', 'Custom Response');
