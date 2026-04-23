function main_program

%% 参数区

format long;

%有量纲参数

RT=310.*8.314; %R:气体常数  T:温度

alpha=7.5e-11; %细胞单层对水的渗透率

beta_0=3.6e-5; %MS离子通道对离子的渗透率

beta_1=9e-7; %破裂缺口对离子的输运速率

k=5./1e3; %细胞单层的杨氏模量

T_a=0.4./1e3; %细胞单层的主动收缩张力 

T_k=0.8./1e3; %力敏感通道的敏感性

T_m=3.6./1e3; %力敏感通道开放一半的张力大小

T_min=0.44./1e3; %愈合张力

Pi_out=4e5; %外界渗透压

c_0=Pi_out./RT; %外界离子浓度

a=100e-6; %细胞单层总长度

s_0=pi.*a.^2;

lambda=2; %硬化指数

ja=1.2e-5; %主动离子泵率

Gamma=4e-3; %黏附能密度

eta=1e-3; %泊肃叶流动中流体的粘度

b=2.4e-6; %细胞单层破裂时，破裂缺口的直径

h=10e-6; %细胞单层的厚度

ss=0; on=1; %判断通道打开或关闭的判断依据

t_t=0; %破裂的时间

on_number=0; %通道破裂愈合的次数

%无量纲参数

S_0=pi;

a_1=alpha.*T_a.^2./beta_0./RT.^2./a.^2;

a_2=RT.*c_0.*a./T_a;

a_3=pi.*b.^4.*T_a.^2./8./eta./h./RT.^2./a.^4./beta_0;

a_4=ja./beta_0./RT;

a_4_1=a_4;

a_5=pi.*b.^2.*beta_1.*T_a./RT./a.^3./beta_0;

a_6=T_m./T_a;

a_7=T_k./T_a;

a_8=Gamma./T_a;

a_8_1=a_8;

a_9=k./T_a;

a_10=T_min./T_a;

a_11=5;

tau_1=3e10; %a_7变化的时间尺度

tau_2=3e10;  %a_4变化的时间尺度

tc=1e14; %计算时间

tspan=[0 tc]; 

reltol=1e-8; %绝对误差

M=[1 0 0 0;
   0 1 0 0;
   0 0 0 0;
   0 0 0 0];

options=odeset('mass', M, 'RelTol', reltol);

options_1=odeset('mass', M, 'RelTol', reltol);

%% 函数区，对于不同的参数只需要修改对应的变量所在函数即可

    function y = s( r_0, theta_0 ) %鼓包区域细胞单层的面积
        y=2.*pi.*r_0.^2./sin(theta_0).^2.*( 1+cos(theta_0) );  
    end

    function y = T( s, r_0 ) %鼓包区域细胞单层张力
        epsilon=(s-pi.*r_0.^2)./S_0;
        y=a_9.*( exp(lambda.*epsilon)-1 )./lambda+1;
    end

    function y = P( r_0, theta_0, T ) %鼓包内部静水压
        y=2.*T.*sin(theta_0)./r_0;
    end

    function y = Q_w( c, delta_p ) %细胞单层水流
        y=a_1.*( (c-a_2)-delta_p );
    end

    function y = Q_n( t, T, c ) %细胞单层离子流
        A_4=( a_4_1+(a_4-a_4_1).*exp(-t./tau_2) );
        beta_T=1./(1+(exp(-(T-a_6)./a_7 )));
        y=beta_T.*log(a_2./c)+A_4;
    end

    function y = Q_n_1( T, c ) %细胞单层离子流
        beta_T=1./(1+(exp(-(T-a_6)./a_7 )));
        y=beta_T.*log(a_2./c)+a_4;
    end

    function  y = v( r_0, theta_0 ) %鼓包体积
        y=pi.*r_0.^3./sin(theta_0).^3.*(2/3+cos(theta_0)-cos(theta_0).^3./3);
    end

    function dydt = fun_dome( t, y ) % （ss=0，此时鼓包无法发生破裂愈合）
        % V n r_0 theta_0
        s_d=s( y(3), y(4) ); %鼓包区域细胞单层面积
        T_d=T( s_d, y(3) ); %鼓包应力
        p_d=P( y(3), y(4), T_d ); %鼓包内静水压
        c_d=y(2)./y(1); %鼓包内离子浓度
        Q_w_d=Q_w( c_d, p_d ); %水流
        Q_n_d=Q_n( t, T_d, c_d ); %离子流
        v_d=v( y(3), y(4) ); %鼓包体积
        A_8=( a_8_1+(a_8-a_8_1).*exp(-t./tau_1) ); %黏附能密度变化趋势
        dydt=[
            s_d.*Q_w_d;
            s_d.*Q_n_d;
            v_d-y(1);
            A_8./T_d-( 1+cos(y(4)) ) ;
             ];
    end

    function dydt = fun_dome_1( t, y )  % （ss=1，此时鼓包能发生破裂愈合）
        % V n r_0 theta_0
        s_d=s( y(3), y(4) ); %鼓包区域细胞单层面积
        T_d=T( s_d, y(3) ); %鼓包应力
        p_d=P( y(3), y(4), T_d ); %鼓包内静水压
        c_d=y(2)./y(1); %鼓包内离子浓度
        Q_w_d=Q_w( c_d, p_d ); %水流
        Q_n_d=Q_n_1( T_d, c_d ); %离子流
        v_d=v( y(3), y(4) ); %鼓包体积
        Qqw=a_3.*p_d;
        Qqn=a_5.*(c_d-a_2);
%         Qf=atan(200.*(t-t_t)).*2./pi;
        Qf=1;
        dydt=[
            s_d.*Q_w_d-ss.*Qqw.*Qf;
            s_d.*Q_n_d-ss.*Qqn.*Qf;
            v_d-y(1);
            a_8./T_d-( 1+cos(y(4)) ) ;
             ];
         
    	% 加入破裂愈合机制
        if	on>0
            if	T_d>=a_11
                ss=1;
                on=-1; 
                t_t=t;
                on_number=on_number+1;
            end
        elseif	on<0
            if	T_d<=a_10
                ss=0;
                on=1;
                on_number=on_number+1;
            end
        end
         
    end

    function y = plot2( t,y ) %快速画图函数
        %定义变量
        S_d=s( y(:,3), y(:,4) );
        T_d=T( S_d, y(:,3) );
        delta_p_d=P( y(:,3), y(:,4), T_d );
        H_d=y(:,3).*(1+cos(y(:,4)))./sin(y(:,4));
        %画图
        figure(50)
        subplot(221) %鼓包黏附区域半径的变化
        box on
        plot(t,y(:,3),'LineWidth',2);
        set(gca,'FontSize',17,'linewidth',2);
        xlabel('$\tilde t$','LineWidth',20,'interpreter','latex','FontName','Times New Roman','FontSize',30);
        ylabel('$\tilde r_0$  ','LineWidth',20,'interpreter','latex','FontName','Times New Roman','FontSize',30);
        
        subplot(222) %鼓包高度H的变化
        box on
        plot(t,H_d,'LineWidth',2);
        set(gca, 'FontSize',17,'linewidth',2);
        xlabel('$\tilde t$','LineWidth',20,'interpreter','latex','FontName','Times New Roman','FontSize',30);
        ylabel('$\tilde H$ ','LineWidth',20,'interpreter','latex','FontName','Times New Roman','FontSize',30);
        
        subplot(223) %鼓包黏附区域角度的变化
        box on
        plot(t,y(:,4)./pi,'LineWidth',2);
        set(gca,'FontSize',17,'linewidth',2);
        xlabel('$\tilde t$','LineWidth',20,'interpreter','latex','FontName','Times New Roman','FontSize',30);
        ylabel('$\frac{\theta}{\pi}$  ','LineWidth',20,'interpreter','latex','FontName','Times New Roman','FontSize',30);
        
        subplot(224) %鼓包体积V的变化
        box on
        plot(t,y(:,1),'LineWidth',2);
        set(gca,'FontSize',17,'linewidth',2);
        xlabel('$\tilde t$','LineWidth',20,'interpreter','latex','FontName','Times New Roman','FontSize',30);
        ylabel('$\tilde V$  ','LineWidth',20,'interpreter','latex','FontName','Times New Roman','FontSize',30);
    end

%% 寻找稳态的fixed point相关函数

    function y = Y_INT_total( H )%给定H，计算对应的v0、n0、r0、θ0、H、σ、P
      	epsilon=H.^2;
        Ssigma=a_9.*( exp(lambda.*epsilon)-1 )./lambda+1;
        Rr=( H.^2.*(2.*Ssigma-a_8)./a_8 ).^(1./2);
        Ttheta=acos( a_8./Ssigma-1 );
        beta_sigma=1./(1+(exp(-(Ssigma-a_6)./a_7 )));
        delta_p=a_4./beta_sigma;
        Cc=delta_p+a_2;
        Vv=pi.*H.*(3.*Rr.^2+H.^2)./6;
        Nn=Cc.*Vv;
        y=[Vv Nn Rr Ttheta H Ssigma delta_p];
    end

    function y = Y_INT_total_1( )%给定H，计算对应的v0、r0、θ0（初始值未发生破裂）
        sigma=0.4.*a_11;
      	H=(log((sigma-1)./a_9.*lambda+1)./lambda).^(1./2);
        Rr=( H.^2.*(2.*sigma-a_8)./a_8 ).^(1./2);
        Ttheta=acos( a_8./sigma-1 );
        Vv=pi.*H.*(3.*Rr.^2+H.^2)./6;
        y=[Vv Rr Ttheta];
    end

    function y = Y_INT_total_2( )%给定H，计算对应的v0、r0、θ0（初始值就已经破裂）
        sigma=a_8./2.*1.2;
      	H=(log((sigma-1)./a_9.*lambda+1)./lambda).^(1./2);
        Rr=( H.^2.*(2.*sigma-a_8)./a_8 ).^(1./2);
        Ttheta=acos( a_8./sigma-1 );
        Vv=pi.*H.*(3.*Rr.^2+H.^2)./6;
        y=[Vv Rr Ttheta];
    end

%% 画出形貌变化图
%给定a_8的值
a_8=2.1;
%初始的状态是没有破裂的状态
Y_int=Y_INT_total_1();
if isreal(Y_int(2))==1
	y_int=[Y_int(1) Y_int(1) Y_int(2) Y_int(3)];
else
	Y_int=Y_INT_total_2();
	y_int=[Y_int(1) Y_int(1) Y_int(2) Y_int(3)];
end
ttc=[0 8e11];
%给定a_4的值
a_4=8e-6;
on_number=0;ss=0;on=1;[t,y]=ode15s(@(t,y) fun_dome_1(t,y), ttc,  y_int,  options_1);
plot2( t,y );
end