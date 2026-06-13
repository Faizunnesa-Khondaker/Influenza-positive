clc; clear all;

beta=0.3; 

sigma= 0.74718; delta= 0.0028871; rho= 0.32633; mu= 0.2551; 
gamma= 0.21773; eta= 0.10664; tau= 0.040827; zeta= 0.20383; phi= 2.3365;


S0 = 10; V0= 1; I0 = 1; R0 = 1; L0=1; Q0=1;    

% SIR model differential equations.
sir = @(t, y) [ 
    - beta * (y(3)+ zeta* y(6))* y(1) + phi* rho* y(5) + rho* y(2) + delta - (delta + sigma) * y(1);
    sigma * y(1) - rho* y(2) - gamma* beta * (y(3)+ zeta* y(6))* y(2) - delta * y(2);
    gamma* beta * (y(3)+ zeta* y(6))* y(2) + beta * (y(3)+ zeta* y(6))* y(1) - eta * y(3) - delta * y(3);
    eta * y(3) - (phi./(phi - 1)) * rho* y(4) + tau* y(6) - delta * y(4);
    (phi./(phi - 1)) * rho* y(4) - phi* rho* y(5) - mu* beta * (y(3)+ zeta* y(6))* y(5)- delta * y(5);
    mu* beta * (y(3)+ zeta* y(6))* y(5) - tau* y(6) - delta* y(6);
];


tspan = [0 300];
% Initial conditions vector
y0 = [S0; V0; I0; R0; L0; Q0];

% Solve differential equations
[t, y] = ode45(sir, tspan, y0);

% Plot results
figure;
plot(t, y(:,1), 'b', 'LineWidth', 2.5); % Susceptible
hold on;
plot(t, y(:,2), 'c', 'LineWidth', 2.5); % vaccinated
plot(t, y(:,3), 'r', 'LineWidth', 2.5); % Infected
plot(t, y(:,4), 'g', 'LineWidth', 2.5); % Recovered
plot(t, y(:,5), 'm', 'LineWidth', 2.5); % Wanning
plot(t, y(:,6), 'y', 'LineWidth', 2.5); % Secondary
%hold off;

% Add labels and legend
xlabel('Time (weeks) ', 'FontSize', 11);
ylabel('Dynamics of SVIRLQS Population', 'FontSize', 11);
%xlim([0 100]); % Set x-axis limits;
ylim([0 11]); % Set y-axis limits ;
%title('SVIRLQS Epidemiological Model Trajectory');
legend('S(t)', 'V(t)', 'I(t)', 'R(t)', 'L(t)', 'Q(t)');
legend('Location', 'northeast');
grid on;

    
    