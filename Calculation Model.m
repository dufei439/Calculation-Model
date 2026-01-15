clear
w=1000;%药量
h=1000;%水深
r=20;%距离
rou=1000;sigma=0.075;miu=0.001;
g=9.8;gamma=1.4;
Pref=rou.*g.*h;Pv=2338;
Ca=0.5;Cd=2;%参数设置
ttotal=0.2;%计算总时长
%%%%%%%%%%%气泡的计算
R(1)=Rcusi(w,h);R1(1)=R1cusi(h);
P0=Pcusi(h);
c=Csui(h);
v(1)=0;
v1(1)=(g.*R(1)-3/8*Cd.*v(1).*abs(v(1))-3.*Ca.*R1(1).*v(1))./(Ca.*R(1));
dPt(1)=0;
Pb(1)=P0+Pv-2.*sigma./R(1)-4.*miu.*R1(1)./R(1);
R2(1)=((1+R1(1)./c).*(Pb(1)-Pref)./rou+R(1)./(rou.*c).*dPt(1)+0.25.*(1+R1(1)./c).*v(1).^2+...
    R(1)./(2.*c).*v(1).*v1(1)-1.5.*(1-R1(1)./(3.*c)).*R1(1).^2)./((1-R1(1)./c).*R(1));
H(1)=(Pb(1)-Pref )/rou;
P(1)=Pref+rou*R(1)/r*((H(1)+0.5*R1(1)^2)-0.5*R(1)/r^3*(R(1)*R1(1)+(r-R(1))/c*(H(1)+0.5*R1(1)^2))^2);%气泡初始条件设置
dt=1e-5;%气泡阶段计算时间步
T(1)=0;
count=2;
while(T<ttotal)%气泡阶段计算总时间
    R1(count)=R1(count-1)+dt*R2(count-1);
    R(count)=R(count-1)+dt*R1(count-1);
    v(count)=v(count-1)+dt*v1(count-1);
    Pb(count)=P0.*(R(1)./R(count)).^(3*gamma)+Pv-2.*sigma./R(count)-4.*miu.*R1(count)./R(count);
    dPt(count)=(Pb(count)-Pb(count-1))./dt;
    v1(count)=(g.*R(count)-3./8.*Cd.*v(count).*abs(v(count))-3.*Ca.*R1(count).*v(count))./(Ca.*R(count));
    R2(count)=((1+R1(count)./c).*(Pb(count)-Pref)./rou+R(count)./(rou.*c).*dPt(count)+0.25.*(1+R1(count)./c).*v(count).^2+...
    R(count)./(2.*c).*v(count).*v1(count)-1.5.*(1-R1(count)./(3.*c)).*R1(count).^2)./((1-R1(count)./c).*R(count));
    H(count)=(Pb(count)-Pref )/rou;
    P(count)=Pref+rou*R(count)/r*((H(count)+0.5*R1(count)^2)-0.5*R(count)/r^3*(R(count)*R1(count)+(r-R(count))/c*(H(count)+0.5*R1(count)^2))^2);
    T(count)=T(count-1)+dt;
    count=count+1;
end
T=T+ts(w,h);%气泡开始计算时间
P=P-rou*g*h;
%%%%%%%%%%%冲击波的计算
rr=r./((w/1630/4*3/pi).^(1/3));%计算无量纲距离
tt=tmin(rr,h);
ttt=tminn(rr,h);
tttt=min(tt,ttt);%计算冲击波结束的无量纲时间
if(tttt/(1240/((w/1630/4*3/pi).^(1/3)))<T(1))
    tfs=tttt;
else
    tfs=T(1)*(1240/((w/1630/4*3/pi).^(1/3)));
end
ddt=0.0001;%冲击波计算无量纲时间步
t1=0:ddt:tfs;
da=length(t1);
rrr=ones(1,da);
rrr(1,:)=rr;
hh=ones(1,da);
hh(1,:)=h;
pfs=fs1000(rrr,hh,t1);%冲击波压力计算
t1=t1./(1240/((w/1630/4*3/pi).^(1/3)));%时间有量纲化
%%%%%%%%%%画图
if(tfs==T(1))
    t=[t1 T];
    p=[pfs P];
    plot(t,p);
else
   tlian=T(1);
   dddt=(tlian-t1(end))./50;
   t2=t1(end):dddt:tlian;
plian=P(1);
n=length(t2);
   for i=1:n
    p2(i)=pfs(end)+(plian-pfs(end))./(tlian-t1(end))*dddt*(i-1);
   end
t=[t1 t2 T];
p=[pfs p2 P];
plot(t,p);
end
function y=Rcusi(w,h)
y=(3.869e-18.*h.^4-1.566e-13.*h.^3+2.537e-9.*h.^2-2.447e-5.*h+0.2548).*w.^0.3333;
end
function y=R1cusi(h)
y=2.667e-7.*h.^2-0.009671.*h+108.8;
end
function y=Pcusi(h)
y=0.1013.*h.^2+1150.*h+2741000;
end
function y=Csui(h)
y=0.02132.*h+1540;
end
function y=ts(w,h)
y=(2.583e-20.*h.^4-8.484e-16.*h.^3+1.175e-11.*h.^2-1.036e-7.*h+0.0008426).*w.^0.3333;
end
function y=tmin(r,h)
y=345.8*r.^(0.04669).*(h+10000).^(-0.338);
end
function y=tminn(r,h)
y=1249*r.^(0.0615).*h.^(-0.5356);
end
function y=fs1000(r,h,t)
y=(1000000.*(0.02149.*(r.^(-1.238)).*h+3052.*(r.^-1.554)+513.2.*(r.^-1.009))+30000.*h.*(r.^-1)).*(0.0862.*exp(-0.0926.*t.*(r.^-0.2094).*(h.^0.0111))+0.9138.*exp(-0.8973.*t.*(r.^-0.2094).*(h.^0.0111)))-30000.*h.*(r.^-1);
end