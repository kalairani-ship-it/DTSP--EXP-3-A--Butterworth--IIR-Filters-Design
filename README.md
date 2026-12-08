# EXP 3 : IIR-BUTTERWORTH-FITER-DESIGN

## AIM: 

 To design an IIR Butterworth filter  using SCILAB. 

## APPARATUS REQUIRED: 
PC installed with SCILAB. 

## PROGRAM (LPF): 

~~~
clc;
clear;
close;

// Given specifications
T = 1;
wp = 0.35*%pi;
ws = 0.7*%pi;
Ap = 0.9;
As = 0.275;

// STEP 1: Calculate filter order
N = ceil(log((1/As^2-1)/(1/Ap^2-1)) / ...
(2*log(ws/wp)));

disp(N,"Filter order");

// STEP 2: Calculate analog cutoff frequency
Oc = wp / ((1/Ap^2-1)^(1/(2*N)));

disp(Oc,"Analog cutoff frequency");

// STEP 3: Odd order Butterworth transfer function

// Since N = 3, (N-1)/2 = 1
b1 = 2*sin(%pi/(2*N));

disp(b1,"b1 value");

// H(s) = Oc/(s+Oc) *
//        Oc^2/(s^2+b1*Oc*s+Oc^2)

// STEP 4: Calculate analog poles

p = zeros(1,N);

for k = 1:N
    theta = %pi/2 + (2*k-1)*%pi/(2*N);
    p(k) = Oc*exp(%i*theta);
end

disp(p,"Analog poles");

// STEP 5: Calculate residues

r = zeros(1,N);

for k = 1:N
    d = 1;

    for m = 1:N
        if m <> k then
            d = d*(p(k)-p(m));
        end
    end

    r(k) = Oc^N/d;
end

disp(r,"Residues");

// STEP 6: Impulse invariant transformation

q = exp(p*T);

// Polynomial multiplication function
function c = pmul(a,b)

    c = zeros(1,length(a)+length(b)-1);

    for i = 1:length(a)
        for j = 1:length(b)
            c(i+j-1) = c(i+j-1)+a(i)*b(j);
        end
    end

endfunction

// Denominator coefficients
a = 1;

for k = 1:N
    a = pmul(a,[1 -q(k)]);
end

// Numerator coefficients
num = zeros(1,N);

for k = 1:N

    temp = 1;

    for m = 1:N
        if m <> k then
            temp = pmul(temp,[1 -q(m)]);
        end
    end

    num = num + T*r(k)*temp;

end

// Convert into real coefficients
a = real(a);
num = real(num);

// Normalize
num = num/a(1);
a = a/a(1);

disp(num,"Numerator coefficients");
disp(a,"Denominator coefficients");

// STEP 7: Frequency response

w = 0:0.01:%pi;

H = zeros(1,length(w));

for i = 1:length(w)

    z = exp(-%i*w(i));

    n = 0;
    d = 0;

    for k = 1:length(num)
        n = n+num(k)*z^(k-1);
    end

    for k = 1:length(a)
        d = d+a(k)*z^(k-1);
    end

    H(i) = n/d;

end

// STEP 8: Plot frequency response

figure();

plot(w/%pi,abs(H));

xlabel("Normalized Frequency (w/pi)");
ylabel("Magnitude");
title("Butterworth IIR Low Pass Filter");
xgrid();

// STEP 9: Direct Form coefficients

disp("Direct Form I and II coefficients");

disp(num,"b coefficients");
disp(a,"a coefficients");
;

~~~

## PROGRAM (HPF): 



## PROGRAM (BPF):



## PROGRAM (BSF):



## OUTPUT (LPF) : 


## OUTPUT (HPF) :


## OUTPUT (BPF) : 


## OUTPUT (BSF) : 

## RESULT: 
