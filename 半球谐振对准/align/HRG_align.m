ccc;
glvs;
ts = 0.01; 
T = 2000;
t = (ts:ts:T)';          % 时间列向量
nn = 2; nts = nn*ts;
len = length(t);
att0 = [0; 0; 0]*glv.deg; pos0 = posset(34,0,0); avp0 = [att0; rep3(0); pos0];
eth = earth(pos0);
wnie = eth.wnie;         % n系地球自转
fn = -eth.gn;            % 静基座下加速度计应测比力
Cnb = eye(3);
dtheta_static = Cnb' * wnie * ts;
dvel_static   = Cnb' * fn   * ts;
imu0 = zeros(len,7);
imu0(:,1:6) = repmat([dtheta_static; dvel_static]', len, 1);
imu0(:,7)   = t;
% imuswa0 = ai2swa(imu0, 0.2735, 0*glv.dph, 0*glv.deg, 0*glv.deg);   imuplot(imuswa0,-2);
%% HRG
k_i = 0.2735;    % 驻波进动系数
kb1 = [1;1;1]*glv.dph;    dkb1  = [0.1;0.2;0.3]*glv.dph;  % 名义ADB幅值与误差真值
phib0 = [1;2;3]*glv.deg;  dphib0 = [0.1;0.2;0.3]*glv.deg; % 名义ADB相位与误差真值
dkbf  = [80;90;100]*glv.ppm;            % 自激励角速率系数误差真值
wf = 1*glv.dps;                         % 自激励标称角速率
k1_true   = kb1 - dkb1;   phi0_true = phib0 - dphib0;
a0 = [0;0;0]*glv.deg;
N90 = round(90/ts);
idx = (0:len-1)';                       
sgn = (-1).^floor(idx/N90);             % +1, -1, +1, -1
wf_cmd = repmat(wf*sgn, 1, 3);  
wf_true = wf_cmd .* repmat((1-dkbf(:))', len, 1); % 加入自激励角速率比例系数误差
swa_true = ai2swa(imu0, k_i, k1_true, phi0_true, a0, wf_true); imuplot(swa_true,-2);
imu = swa2ai(swa_true, k_i, kb1, phib0, wf_cmd);
imuerr = imuerrset([0.001;0.002;0.003], [10;20;30], 0.0001, 0.1);
imu_use = imuadderr(imu,imuerr); % 加入角速率测量误差
% imuplot(imu_use);  
%% 滤波
davp0 = avperrset([1;2;10],rep3(0),rep3(0)); % arcmin
ins = insinit(avpadderr(avp0,davp0), ts);
time_z = 1;
%% 21维 Xb KF
kf = [];
kf.Pxk = diag([ ...
    rep3([1;2;10])*glv.min; ...    % phi arcmin
    rep3(0.1); ...          % dv         
    rep3(5e-3)*glv.dph; ...
    rep3(50)*glv.ug; ...
    rep3(500)*glv.ppm; ...     
    rep3(0.5)*glv.dph; ...          
    rep3(0.5)*glv.deg])^2;
rk = rep3(1e-2);    
kf.Hk = zeros(3,21);kf.Hk(:,4:6) = eye(3);
kf.Rk = diag(rk)^2;
kf.Qt = diag([imuerr.web; imuerr.wdb])^2;
kf.nts = nts;
kf.Gammak = zeros(21,6);
kf = kfinit0(kf, nts);
iout = 1;[avp, xkpk] = prealloc(fix(len/nn), 10, 2*kf.n+1);
for k = 1:nn:len-nn+1
    k1 = k + nn - 1;
    wvm = imu_use(k:k1,1:6); t = imu_use(k1,end);
    ins = insupdate_nopos(ins, wvm);
    A = swa_true(k1,1:3)';   % 当前时刻驻波角
    Df_k = diag(wf_cmd(k1,1:3)/k_i);
    Dc_k = diag(cos(4*(A - phib0))./k_i);
    Ds_k = diag(4*kb1.*sin(4*(A - phib0))./k_i);
    [kf.Phikk_1, kf.Ft] = kffktemp33(ins, Df_k, Dc_k, Ds_k);
    kf.Gammak(1:3,1:3) = -ins.Cnb; kf.Gammak(4:6,4:6) =  ins.Cnb;
    kf = kfupdate(kf);   % 时间更新
    if mod(k1, round(time_z/ts)) == 0        % 1s速度量测更新
        kf = kfupdate(kf, ins.vn, 'M');
        % ins.qnb = qdelphi(ins.qnb, kfg.xk(1:3)); kfg.xk(1:3) = 0;
        % [ins.qnb, ins.att, ins.Cnb] = attsyn(ins.qnb);
        ins.vn = ins.vn - kf.xk(4:6); kf.xk(4:6) = 0; %反馈速度误差
        avp(iout,:) = [ins.avp', t];
        xkpk(iout,:) = [kf.xk; diag(kf.Pxk); t]';
        iout = iout + 1;
    end
end
avp(iout:end,:) = [];
xkpk(iout:end,:) = [];
plotxk([sqrt(xkpk(:,22:end-1)),xkpk(:,end)]);
plotxk(xkpk(:,[1:21,end]));

function [Fk, Ft] = kffktemp33(ins, Df_k, Dc_k, Ds_k)
    Ft = zeros(21, 21);
    %Phi
    f_RMh = 1/ins.eth.RMh; f_RNh = 1/ins.eth.RNh; tl = ins.eth.tl;
    Mav=zeros(3); Mav(2)=f_RNh; Mav(3)=f_RNh*tl; Mav(4)=-f_RMh;
    Ft(1:3,1:3) = askew(-ins.eth.wnie);
    % Ft(1:3,4:6) = Mav;
    Ft(1:3,7:9) = -ins.Cnb;
    Ft(1:3,13:15) = ins.Cnb*Df_k;
    Ft(1:3,16:18) = ins.Cnb*Dc_k;
    Ft(1:3,19:21) = ins.Cnb*Ds_k;
    %dv
    Avn = askew(ins.vn);
    Awn = askew(2*ins.eth.wnie + ins.eth.wnen);
    Mvv = Avn*Mav - Awn;
    Ft(4:6,1:3) = askew(ins.fn); 
    % Ft(4:6,4:6) = Mvv;
    Ft(4:6,10:12) = ins.Cnb;

    Fk = eye(21) + Ft*ins.nts;
end