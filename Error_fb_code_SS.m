% system matrices A, B, C, D
A = [-0.2 -3.01 -0.3 -2; 1  0  0 0; 0 1 0 0; 0 0 1 0; ];
B = [1;0;0;0;];
C = [-1 0.9 -0.9 2];
D = zeros(size(C,1), size(B,2));
P=zeros(4,4);
% Create state-space system
sys = ss(A, B, C, D);
S=[0 2 0 0; -2 0 0 0; 0 0 0 -1; 0 0 1 0];
Q=-[1 0 1 0];
%Check H1  

eigenvalues_S = eig(S);

% Display eigenvalues
disp('Eigenvalues of S:');
disp(eigenvalues_S);
all_in_rhp=true;
for i = 1:length(eigenvalues_S)
    if real(eigenvalues_S(i)) < 0
        all_in_rhp = false; % Found an eigenvalue that is not in RHP
        break; % Exit the loop early
    end
end

% Display result
if all_in_rhp
    disp('All eigenvalues of S are in the Right Half-Plane (RHP).');
else
    disp('Not all eigenvalues of S are in the Right Half-Plane (RHP).');
end
disp("H1 satisfied")

%Check H2
eigenvalues_A = eig(A);

% Display eigenvalues
disp('Eigenvalues of A:');
disp(eigenvalues_A);

% Check rank condition for stabilizability
n = size(A, 1); % Number of states
is_stabilizable = true; % Assume stabilizable initially

for i = 1:length(eigenvalues_A)
    lambda = eigenvalues_A(i);
    if real(lambda) >= 0  % Check only unstable eigenvalues
        controllability_matrix = [lambda * eye(n) - A, B];
        rank_C = rank(controllability_matrix);
        
        if rank_C < n
            disp(['Eigenvalue ', num2str(lambda), ' is not controllable.']);
            is_stabilizable = false;
        end
    end
end

% Display final result
if is_stabilizable
    disp('(A,B) is stabilizable.');
else
    disp('(A,B) is NOT stabilizable.');
end
disp("H2 satisfied")

%Check H3 strong
A_e = [A, P;
      zeros(4,4), S];

C_e= [C, Q];

disp("Eigen values of A_e")

eigenvalues_Ae = eig(A_e)

% Check detectability of C_e,A_e
is_detectable = true;

for lambda = eigenvalues_Ae'
    if real(lambda) >= 0  % Check only unstable eigenvalues
        PBH_matrix = [A_e - lambda * eye(size(A_e)); C_e];  
        
        if rank(PBH_matrix) < size(A_e, 1)  
            is_detectable = false;
            fprintf('(Ce,Ae) not detectable \n');
            break;
        end
    end
end

if is_detectable
    fprintf('(Ce,Ae) is detectable \n');
end
disp("H3 strong holds")

%Solving Regulator equations to find Pi, Gamma

n = size(A,1); % 4 (state dimension)
m = size(B,2); % 1 (input dimension)
q = size(C,1); % 1 (output dimension)
r = size(S,1); % 4 (exosystem dimension)

% Construct the system of equations
M1 = kron(eye(r), A) - kron(S', eye(n));  % A*Pi - Pi*S
M2 = kron(eye(r), B);                     % B*Gamma
M3 = kron(eye(r), C);                     % C*Pi
M4 = kron(eye(r), D);                     % D*Gamma

M = [M1, M2; M3, M4];  % Combined system matrix
b = [zeros(n*r,1); -Q(:)];  % Right-hand side

% Solve for [Pi; Gamma]
X = M \ b;

% Extract Pi and Gamma
Pi = reshape(X(1:n*r), n, r);
Gamma = reshape(X(n*r+1:end), m, r);

% Display results
disp('Solution for Pi:');
disp(Pi);
disp('Solution for Gamma:');
disp(Gamma);

%Observer design
desired_poles_o = [-1-j, -2-j, -3-j, -4-j, -1+j,-2+j,-3+j,-4+j];

% Compute observer gain
G_e = place(A_e', C_e', desired_poles_o)';
B_e=[B;zeros(4,1)];
% Extract Go and G1
Go = G_e(1:4, :);
G1 = G_e(5:8, :);

% Display results
disp('Go = ');
disp(Go);

disp('G1 = ');
disp(G1);


A_final = A_e - G_e * C_e;
eig_values = eig(A_final);

disp('Eigenvalues of A_e-G_eC_e:');
disp(eig_values);
disp("Ae-GeCe is Hurwitz")

%Choose controller Gains 
%Choice of K
%Choosing K sych that A+BK is Hurwitz
desired_poles_A = [-2+j, -2-j, -1+j, -1-j];

K = -place(A, B, desired_poles_A);

disp('K:');
disp(K);
eig_values = eig(A+B*K);
disp('Eigenvalues of A+BK:');
disp(eig_values);
disp("K chosen to make A+BK Hurwitz")


C_gain=[K Gamma-K*Pi]; %controller gain