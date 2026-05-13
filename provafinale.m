clear all; close all; clc;

N = 500;           % Popolazione totale
beta = 1;        % Tasso di trasmissione
gamma = 0.1;        % Tasso di guarigione
I0 = 1;             % Infetti iniziali
S0 = N - I0;        % Suscettibili iniziali
giorni = 60;       % Giorni di simulazione

%ODE
ode_fun = @(t, y) [
    -(beta/N) * y(1) * y(2);
    (beta/N) * y(1) * y(2) - gamma * y(2)
];

[t_ode, y_ode] = ode45(ode_fun, [0 giorni], [S0; I0]);
S_ode = y_ode(:, 1);
I_ode = y_ode(:, 2);
R_ode = N - S_ode - I_ode;

%Gillespie
t_m = 0; S_m = S0; I_m = I0; R_m = 0;
T_out = t_m; S_out = S_m; I_out = I_m; R_out = R_m;

while t_m < giorni && I_m > 0
    w1 = beta * S_m * I_m / N;
    w2 = gamma * I_m;
    W0 = w1 + w2;
    
    if W0 == 0; break; end 
    
    dt = -log(rand()) / W0;
    t_m = t_m + dt;
    
    if rand() < (w1 / W0)
        S_m = S_m - 1; I_m = I_m + 1;
    else
        I_m = I_m - 1; R_m = R_m + 1;
    end
    
    T_out(end+1) = t_m; S_out(end+1) = S_m; 
    I_out(end+1) = I_m; R_out(end+1) = R_m;
end

%Plot
subplot(3, 1, 1); hold on; grid on;
plot(t_ode, S_ode, 'b', 'LineWidth', 2, 'DisplayName', 'Deterministico (ODE)');
stairs(T_out, S_out, 'b-', 'LineWidth', 1, 'DisplayName', 'Stocastico (Markov)');
ylabel('Suscettibili (S)'); title('Dinamica dei Suscettibili'); legend('Location','best');

subplot(3, 1, 2); hold on; grid on;
plot(t_ode, I_ode, 'r', 'LineWidth', 2, 'DisplayName', 'Deterministico (ODE)');
stairs(T_out, I_out, 'r-', 'LineWidth', 1, 'DisplayName', 'Stocastico (Markov)');
ylabel('Infetti (I)'); title('Dinamica degli Infetti'); legend('Location','best');

subplot(3, 1, 3); hold on; grid on;
plot(t_ode, R_ode, 'g', 'LineWidth', 2, 'DisplayName', 'Deterministico (ODE)');
stairs(T_out, R_out, 'g-', 'LineWidth', 1, 'DisplayName', 'Stocastico (Markov)');
xlabel('Tempo (giorni)'); ylabel('Rimossi (R)'); title('Dinamica dei Rimossi'); legend('Location','best');

