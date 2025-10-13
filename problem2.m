clc,clear,close all;
py=-200;    %可改
R=350;
r=0;
jinggao=4.6;kuan=6.8;   %长和宽  可改
gao=5 ;   %高  可改
distance=kuan+5;   
x=R;y=0;
while (py+100+r)<=R 
    RR=100+r; %到集热器的距离
    %jianju_jiaodu=distance/RR;
    jianju_jiaodu=2*asin(distance/(2*RR));
    theta=linspace(0,2*pi,ceil(2*pi/jianju_jiaodu));
    xx=RR*cos(theta);yy=RR*sin(theta);
    x=[x,xx];y=[y,yy];
    r=r+distance;
end
y=y+py;
rr=sqrt(x.^2+y.^2);
index_to_remove=find(rr>=350);
index_to_keep=setdiff(1:length(x),index_to_remove);
x=x(index_to_keep);y=y(index_to_keep);
figure

scatter(x,y,10);
XY=[x',y'];
set(gcf,'Position',[200,200,600,600]);
axis equal;

%%
D=[-59,-28,0,31,61,92,122,153,184,214,245,275]';
ST=[9,10.5,12,13.5,15];
haiba=3000;
weidu=2*pi*39.4/360;jingdu=98.5;
n_ref=0.92;
[xx,yy]=meshgrid(linspace(-kuan,kuan,10*jinggao/kuan),linspace(-jinggao,jinggao,10*jinggao/kuan));
xx=xx(:);yy=yy(:);
aa=0.4234-0.00821*3*3;bb=0.5055+0.00595*(6.5-3)^2;cc=0.2711+0.01858*(2.5-3)^2;
G0=1.366;
E_field=0;
%% 预分配内存
point_aver_n=zeros(length(x),1);

point1=ones(100,1);
point2=ones(100,1);
jieduan_point=ones(100,1);

%%
n=zeros(12,5,length(x));
ncos=zeros(12,5,length(x));
nsb=zeros(12,5,length(x));
ntrun=zeros(12,5,length(x));
table1=zeros(12,5);
regonglv=zeros(5,length(x));
cwait=waitbar(0,"正在计算...");
for i=1:12
    sin_chiwei=sin(2*pi*D(i)/365)*sin(2*pi*23.45/360); %太阳赤纬角
    chiwei=asin(sin_chiwei);
    for j=1:5
        w=pi*(ST(j)-12)/12;
        sin_alphs=cos(chiwei)*cos(weidu)*cos(w)+sin(chiwei)*sin(weidu);   %高度角
        gaodu=asin(sin_alphs);
        cos_gammas=(sin(chiwei)-sin(gaodu)*sin(weidu))/(cos(gaodu)*cos(weidu)); %方位角
        fangwei=real(acos(cos_gammas));
        if ST(j)>12
            fangwei=2*pi-fangwei;
        end
        fangwei=-fangwei+pi/2;
        gaodu=pi/2-gaodu;
        DNI(j)=G0*(aa+bb*exp(-cc/sin(pi/2-fangwei)));
        r_sun=[-sin(gaodu)*cos(fangwei),-sin(gaodu)*sin(fangwei),-cos(gaodu)]; %入射光线
        for k=1:length(x) 
            r_m=[-x(k),py-y(k),84-gao]; %发射光线
            dhr=norm(r_m);   
            r_m=r_m/dhr; 
            r_f=r_m-r_sun; %镜子法向
            r_f=r_f/norm(r_f);
        
            beta=acos(dot(r_f,r_m));
            
            theta1=acos(r_f(3));  %与z轴(绕y轴旋转)的角度
            theta2=angle(r_f(1)+1i*r_f(2)); %与x轴(绕z轴旋转)的角度
            XuanZhuan=matric(theta2,theta1);
            %%
            R=real(sqrt((x-x(k)).^2+(y-y(k)).^2));
            [~,index]=sort(R);
            for b=1:100
                xyz=XuanZhuan*[xx(b),yy(b),0]'+[XY(k,:),gao]'; 
                for a=2:13
                    r_m2=[-x(index(a)),py-y(index(a)),84-gao];
                    dhr2=norm(r_m2);   
                    r_m2=r_m2/dhr2; 
                    r_f2=r_m2-r_sun; %镜子法向
                    r_f2=r_f2/norm(r_f2);

                    theta3=acos(r_f2(3));
                    theta4=angle(r_f2(1)+1i*r_f2(2));
                    XuanZhuan2=matric(theta4,theta3);
                    XYZ=judge(r_sun,r_f2,xyz',[x(index(a)),y(index(a)),gao],XuanZhuan2);
                    XYZ2=judge(r_m,r_f2,xyz',[x(index(a)),y(index(a)),gao],XuanZhuan2);
                    if ((XYZ(1)<=kuan) && (XYZ(1)>=-kuan)) && ((XYZ(2)<=jinggao) && (XYZ(2)>=-jinggao))
                        point1(b)=0;
                    end
                    if ((XYZ(1)<=kuan) && (XYZ(1)>=-kuan)) && ((XYZ(2)<=jinggao) && (XYZ(2)>=-jinggao))
                        point2(b)=0;
                    end
                end
                flag=jieduan(xyz',r_m);
                if flag==0
                    jieduan_point(b)=0;
                    break;
                end
            end
            RR=sqrt(x(k)^2+(y(k)-py)^2+(84-gao)^2);
            nat=0.99321-0.0001176.*RR+1.97e-8*RR.^2;
            ntrun(i,j,k)=sum(jieduan_point)/100;
            nsb(i,j,k)=(sum(point1)/100)*(sum(point2)/100);
            ncos(i,j,k)=cos(beta);
            n(i,j,k)=ntrun(i,j,k)*nsb(i,j,k)*ncos(i,j,k)*n_ref*nat;
            regonglv(j,k)=n(i,j,k)*DNI(j)*1*1;
                
            point1=ones(100,1);
            point2=ones(100,1);
            jieduan_point=ones(100,1);

            jindu=((i-1)*5*length(x)+(j-1)*length(x)+k)/(60*length(x));
            waitbar(jindu,cwait,['已经完成..',num2str(i),'月',num2str(ST(j)),'点 ',num2str(k)]);
            
        end
    end
    table1(i,end)=squeeze(mean(regonglv,'all'));
end
%%
table1(:,1)=squeeze(mean(n,[2,3]));
table1(:,2)=squeeze(mean(ncos,[2,3]));
table1(:,3)=squeeze(mean(nsb,[2,3]));
table1(:,4)=squeeze(mean(ntrun,[2,3]));

table2=mean(table1)
point_aver_n=squeeze(mean(n,[1,2]));
regonglv_zong=table2(end)*length(x)*kuan*jinggao
figure
scatter(x,y,15,point_aver_n);
colormap jet
colorbar;
drawnow;
set(gcf,'Position',[200,200,600,600]);
axis equal;

figure
hold on
plot(1:12,table1(:,1),'LineWidth',2,'Marker','+')
plot(1:12,table1(:,2),'LineWidth',2,'Marker','o')
plot(1:12,table1(:,3),'LineWidth',2,'Marker','*','LineStyle','-.')
plot(1:12,table1(:,4),'LineWidth',2,'Marker','square')
plot(1:12,ones(12,1)*n_ref,'LineWidth',2,'Marker','pentagram','LineStyle','--')
%plot(1:12,table1(:,5),'LineWidth',2,'Marker','.')
legend('光学效率','余弦效率','阴影遮挡效率','截断效率','镜面反射效率')
set(gcf, 'Renderer', 'opengl');
%%
function xuanzhuan_matric=matric(jiaodu1,jiaodu2)
%jiaodu1 绕z轴旋转 jiaodu2 绕y轴旋转
A=[cos(jiaodu2),0,sin(jiaodu2)
     0          ,1,     0
    -sin(jiaodu2),0,cos(jiaodu2)];
B=[cos(jiaodu1),-sin(jiaodu1),0
    sin(jiaodu1),cos(jiaodu1),0
     0      ,0        ,1];
xuanzhuan_matric=B*A;
end
%%

function XYZ=judge(vactor1,vactor2,xyz1,xyz2,matric)
%vactor1 向量   vactor2 另一面镜子法向   
%xyz1发射点   xyz2 另一面镜子的中心的全场坐标
%matric 另一面镜子的旋转矩阵

lamda=(dot(vactor2,xyz2-xyz1))/(dot(vactor1,vactor2));
xyz=lamda*vactor1'+xyz1';
XYZ=inv(matric)*(xyz-xyz2');
end
%%
function flag=jieduan(xyz,r_m)
a=r_m(1)^2+r_m(2)^2;
b=2*dot(xyz([1,2]),r_m([1,2]));
c=xyz(1)^2+xyz(2)^2-3.5^2;
delta=b^2-4*a*c;
if delta<0
    flag=0;
else
    delta=sqrt(delta);
    lamda1=(-b+delta)/(2*a);lamda2=(-b-delta)/(2*a);
    lamda=[lamda1,lamda2];
    la=min(abs(lamda));
    Z=la*r_m(3)+xyz(3);
    if (Z>=80) && (Z<=88)
        flag=1;
    else
        flag=0;
    end
end
end






