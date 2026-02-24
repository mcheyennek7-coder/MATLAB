
%Defining the array variables for limestone(1), granite(2) and basalt(3) 

v = [0.25, 0.28, 0.25]; % poissons ratio
E = [34, 50.7, 60]; % young's modulus
u = [E/(2*(1+v(1))), E/(2*(1+v(2))), E/(2*(1+v(3)))]; % shear modulus
K = [E/(3*(1-2*v(1))), E/(3*(1-2*v(2))), E/(3*(1-2*v(3)))]; % bulk modulus
p = linspace(2.4, 3.1, 140); %density
Material = ["Limestone", "Granite", "Basalt"];

% lower bounds for Bisection, newton-Rephson and secant methods
x_l = [ 2.4, 2, 3 ];
x_u = [ 3.1, 2, 3 ];

%bisect results
bi_root = [1,2,3];
bi_er = [0,0,0];
bi_iter = [0,0,0];

%newton raphson results
nr_root = [1,2,3]; %return roots of 3 materials
nr_er = [0,0,0]; %return approx relative error return of 3 materials
nr_iter = [0,0,0]; %return numer of iterations for convergence 3 materials

%secant results
sr_root = [1,2,3]; %return roots of 3 materials
sr_er = [0,0,0]; %return approx relative error return of 3 materials
sr_iter = [0,0,0]; %return numer of iterations for convergence 3 materials

es = 1e-6; % stopping criteria or resolution 
max_it = 50; % max iterations


% For loop for the 3 materials to compute
for i = 1:3
    %creating the function V as a function of density
    Vp = ((K(i)+(4/3)*u(i))/(p(i)))^(1/2);
    %call the bisection method
    [bi_root(i), bi_er(i), bi_iter(i)] = bisectmeth(Vp(i), x_l(i), x_u(i));
    %call the newton raphson method
    %calc derivative of Vp
    dVp = diff(Vp,p); % calc derivative of Vp
    [nr_root(i), nr_er(i), nr_iter(i)] = newton_raphson(Vp(i),dVp(i),x_l(i),es,max_it);
    %call the secant method
    [sr_root(i), sr_er(i), sr_iter(i)] = secant_method(Vp(i),x_l(i),x_u(i));
end

%Bisection Method
function [xroot,ea,iter] = bisectmeth(V_p, xl, xu)
v = [0.25, 0.28, 0.25]; % poissons ratio
E = [34, 50.7, 60]; % young's modulus
u = [E/(2*(1+v(1))), E/(2*(1+v(2))), E/(2*(1+v(3)))]; % shear modulus
K = [E/(3*(1-2*v(1))), E/(3*(1-2*v(2))), E/(3*(1-2*v(3)))]; % bulk modulus
p = linspace(2.4, 3.1, 140); %density

Vp = ((K(1i)+(4/3)*u(1i))/(p(1i)))^(1/2);
%Inputs
%   fun: V_p user defined function that defines the roots problem
%   xl:     lower bound of initial bracket
%   xu:     upper bound of initial bracket
%
%Outputs
%   xroot:  root estimate 
%   ea:     approximate relative error in root estimate
%   iter:   number of iterations required for convergence
    es = 1e-6; %stopping tolerance
    xroot = xl; %initial guesses
    for iter = 1:3
        xr_old = xroot;
        xroot = (xl+xu)/2;
        ea = (xroot-xr_old)/xroot; 
        test = V_p(xl)*V_p(xroot);
        if test < 0
            xu = xroot;
        elseif test > 0 
            xl = xroot;
        else
            ea = 0; %test = 0 means we hit the root exactly
        end
        if abs(ea) <= es, break, end
    end
end 

%Newton Raphson Method
function [xroot,ea,iter] = newton_raphson(V_p,dfdx,xi,es,max_it,varargin)
%[xroot,es,iter] = newtonraphson(fun,dfdx,xi,es,max_it,p1,p2,...)
%
%Newton-Raphson Method for the solution of a roots problem
%
%Inputs
%   fun:    user defined function that defines the roots problem
%   dfdx:   derivative of input function 
%   xi:     initial guess - lower bound
%
%   es:     optional stopping criterion, default is es = 1E-6
%   max_it: optional maximum iterations, default is max_it = 50
%   p1,p2,...   optional parameter inputs for function evaluation
%
%Outputs
%   xroot:  root estimate 
%   ea:     approximate relative error in root estimate
%   iter:   number of iterations required for convergence

    if nargin < 3, error('Two few inputs, read help comments'), end
    if nargin<4||isempty(es), es=1e-6;end
    if nargin<5||isempty(max_it), max_it=50;end
  
    xroot = xi; %initial guesses
    for iter = 1:max_it
        xr_old = xroot;
        xroot = xr_old - V_p(xr_old,varargin{:})/dfdx(xr_old,varargin{:});
        if xroot ~= 0, ea = (xroot-xr_old)/xroot; end
        if abs(ea) <= es, break, end 
    end
end


%Secant Method

function [xroot,residual,iter_count] = secant_method(V_p,xl,xu,max_it)

%setting x(1) and x(2) to guess values

% Inputs
% V_p = the function we are computing for roots
% xl = initial guess (lower bound first guess)
% xu = upper bound (Second guess)
% es = stopping criteria 1e-6 default tolerance
% max_it = maximum iterations 

% output
% xroot
% iter_count


x(1) = xl;
x(2) = xu; 

iter_count = 0;

for i=3:max_it
        x(i) = x(i-1)-V_p(i-1)*x(i-1)-x(i-2)/(V_p(x(i-1))-V_p(x(i-2)));
        iter_count = iter_count+1;

        if abs((x(i))-x(i-1))/(x(i))*100 < error
            residual = f(x(i));
            xroot = x(i);
            break
           
        end
end

Density = ["Material","vel_b", "vel_s", "vel_nr"];
values_table = table(Density,Material,bisectmeth,raphson_method, secant_method);

subplot(2,1,1)
plot(Vp,bisectmeth);
xlabel('Vp (p)');
ylabel('bisectmeth');
title('Vp bisection method');

subplot(2,1,2)
plot(Vp,newton_raphson)
xlabel('Vp (p)');
ylabel('newtonraphson');
title('Vp newton-raphson method');

subplot(2,1,3)
plot(Vp,secant_method);
xlabel('Vp (p)');
ylabel('secant method');
title('Vp secant method');

end 

% limestone
%v_l = 0.25;
%E_l = 34;
%u_l = E/(2*(1+v_l));
%K_l = E/(3*(1-2*v_l));
%p_l = (K_l + (4/3)*(u_l))/(v_l^2);

%Defining the variables for granite
%v_g = 0.28;
%E_g = 50.7;
%u_g = E/(2*(1+v_g));
%K_g = E/(3*(1-2*v_g));
%p_g = (K_g + (4/3)*(u_g))/(v_g^2);

%Defining the variables for basalt
%v_b = 0.25;
%E_b = 60;
%u_b = E/(2*(1+v_b));
%K_b = E/(3*(1-2*v_b));
%p_b = (K_b + (4/3)*(u_b))/(v_b^2);

