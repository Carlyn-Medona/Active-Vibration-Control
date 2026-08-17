% system matrices A, B, C, D
A = [-0.2 -3.01 -0.3 -2; 1  0  0 0; 0 1 0 0; 0 0 1 0; ];
B = [1;0;0;0;];
C = [-1 0.9 -0.9 2];
D = zeros(size(C,1), size(B,2));

% Create state-space system
sys = ss(A, B, C, D);

% Convert to transfer function
P_tf = tf(sys);
fprintf('Plant Transfer Function P(s):\n');
display(P_tf);

%%Choosing A1,A2
P1=evalfr(P_tf, j*1);
A1 =(2.5-3j)*inv(P1) ; 
disp("P(j1)A1:");
disp(P1*A1);
Aminus1 = conj(A1);


P2=evalfr(P_tf, j*2);
A2 =(2.5+3j)*inv(P2) ; 
disp("P(j2)A2:");
disp(P2*A2);
Aminus2 = conj(A2);



s = tf('s');

%% Define Controller Transfer Function C(s)
s = tf('s');
C_s = (A1 *(s+j*1)+ Aminus1*(s-j*1))/ (s^2 +1) + (A2 *(s+j*2)+ Aminus2*(s-j*2))/ (s^2 +4);
fprintf('\nController Transfer Function C(s):\n');
display(C_s);



%Tuning for epsilon
epsilon = 0.5*1e-3;
step_size = 0.5e-2;
max_iterations = 1000;

stable_epsilon = epsilon; % Store last stable epsilon
iteration = 0;

while iteration < max_iterations
    % Compute Controller in State-Space
    C_ss = ss(epsilon * C_s);
    F = C_ss.A;
    G = C_ss.B;
    H = C_ss.C;
    M = C_ss.D;

    % Compute Closed-Loop System Matrix
    A_cl = [A, B*H; -G*C, F];
    eig_cl = eig(A_cl);

    % Check Stability (All Eigenvalues in Left-Half Plane)
    if any(real(eig_cl) >= 0)
        break; % Stop if instability is detected
    end

    % Store last stable epsilon
    stable_epsilon = epsilon;

    % Increment epsilon
    epsilon = epsilon + step_size;
    iteration = iteration + 1;
end

% Display results
fprintf('\nTuned epsilon: %.7f\n', stable_epsilon);
disp('Eigenvalues of closed-loop system at stable epsilon:');
C_ss = ss(stable_epsilon * C_s);
F = C_ss.A;
G = C_ss.B;
H = C_ss.C;
M = C_ss.D;
A_cl = [A, B*H; -G*C, F];
eig_cl = eig(A_cl);
disp(eig_cl);


%bode plot of the controller
bode(C_s)
grid on
title("Bode plot of C(s) designed using low gain approach")
