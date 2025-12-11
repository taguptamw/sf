function duration = fixed_mortgage_duration(rate, moving_prob, T, freq)

if nargin<4 || isempty(freq)
    freq=12;
end

if nargin<3 || isempty(T)
    T=30;
end

r = rate/freq;
N = T*freq;
p = 1-(1-moving_prob).^(1/freq);

pmt = r / (1 - (1+r)^(-N) );

%payment = zeros(N,1);

current_balance = 1;
duration2 = 0;
for ii=1:N
    %payment(ii) = pmt;
    interest = current_balance * r;
    principal = pmt - interest;
    current_balance = current_balance - principal;

    % Alternative
    pv_pmt = (pmt + p * current_balance) / (1+r)^ii;
    duration2 = duration2 + ii*pv_pmt;

    % Deal with moving
    %payment(ii) = payment(ii) + p * current_balance;
    current_balance = (1-p)*current_balance;
    pmt = (1-p)*pmt;
end

%periods = (1:N)';
%pv_payment = payment ./ (1 + r).^periods;

%period_duration = sum(pv_payment .* periods) / (1+r);
%duration = period_duration / freq;
duration = duration2/((1+r) * freq);

check = zeros(1,2);
%check(1) = sum(pv_payment) - 1;
check(2) = current_balance;