#include<bits/stdc++.h>
#include<omp.h>
using namespace std;
using D=vector<double>;using S=string;
constexpr double pi=M_PI;
struct Run{
 int pc,a,b,rep;bool small;
 mt19937_64 rng;normal_distribution<double>normal;
 Run(int n,int c,int r,bool test):pc(n),a(c%4),b(c/4),rep(r),small(test),rng(1000003ULL*n+r){}
 double U(){return generate_canonical<double,53>(rng);}
 double G(){return normal(rng);}
};
struct Record{
 ostringstream o;
 Record(){o<<setprecision(9);}
 void val(S k,double x){if(!isfinite(x))throw runtime_error("numeric");o<<",\""<<k<<"\":"<<x;}
 void vec(S k,const D&v){o<<",\""<<k<<"\":[";int j=0;for(auto x:v){if(!isfinite(x))throw runtime_error("nonfinite");o<<(j++?",":"")<<x;}o<<"]";}
};
void execute(Run&,Record&);
int main(int argc,char**argv){
 if(argc<5)return 2;
 int pc=stoi(argv[1]),task=stoi(argv[2]);bool quick=argc>5;
 double deadline=omp_get_wtime()+stod(argv[3]);int cnt=quick?8:atoi(getenv("RUNS"));
 vector<S>rows(cnt);int fail=0;
 #pragma omp parallel for schedule(dynamic,1) reduction(+:fail)
 for(int i=0;i<cnt;i++){
    if(omp_get_wtime()>deadline)continue;
    int c=quick?i:task*2+i%2,rep=quick?0:i/2;
    try{Run r(pc,c,rep,quick);Record row;execute(r,row);
        rows[i]="{\"case\":"+to_string(c)+",\"rep\":"+to_string(rep)+row.o.str()+"}";}
    catch(exception&e){fail++;}
 }
 ofstream f(argv[4]);f<<"{\"problem\":\"PC-"<<pc<<"\",\"task\":"<<task<<",\"requested\":"<<cnt<<",\"failed\":"<<fail<<",\"cases\":[";
 int k=0;for(auto&s:rows)if(s.size())f<<(k++?",":"")<<s<<"\n";
 f<<"]}\n";f.close();return !k||!f;
}
// PC-6316/smoke/t2.json contact_shell in SI units, packed upper triangle
const D K={1.1006927696070427e-12, 6.183689439801207e-11, 5.150469079792608e-11, 3.9008159486952294e-10, 3.362277508282728e-11, 1.4002379428457497e-09, 4.012880290558738e-09, 9.503961227897276e-13, 5.338759863702732e-11, 1.3099341439463443e-10, 6.579822589126672e-10, 2.2846042987675884e-09, 3.3587995302820324e-09, 9.567466597246104e-13, 1.1048043468410071e-10, 5.981085858290208e-10, 1.4200540543034517e-09, 4.3298008091987264e-09, 9.93976296164364e-12, 3.7385854557741164e-10, 1.5471156991087997e-09, 3.933716747905681e-09, 8.337861382203964e-12, 1.2736144541816287e-09, 4.853368308760874e-09, 1.566171855101635e-11, 2.6993463575682872e-09, 2.3200704021907844e-11};
void rain(Run&r,Record&o){
 D a={10,15,20,25,30,40,50},m(7),fine(3),mean(7),bulk(3);double eps=0;
 for(int i=0;i<7;i++)m[i]=4*pi/3*1e-15*pow(a[i],3);
 auto rate=[&](D&f,double e,D&z){
  int k=0;for(int i=0;i<7;i++)for(int j=i;j<7;j++){
   double g=K[k++]*pow(e,.25)*f[i]*f[j]*(i==j?.5:1.);
   if(i>=5)z[2]+=g;else if(j>=5)z[1]+=g*m[i];else if(m[i]+m[j]>=4*pi/3*1e-15*35*35*35)z[0]+=g*(m[i]+m[j]);
  }};
 int n=r.small?64:8192;double cov=-.9+.6*r.a;
 for(int j=0;j<n;j++){
  double y=r.G(),x=cov*y+sqrt(1-cov*cov)*r.G(),e=exp(y-.5),L=.001*exp(.7*x-.245);
  double c=log((r.b?20.:14.)*exp(.15*x)),s=.28+.05*r.U(),w=0;D f(7);
  for(int i=0;i<7;i++){f[i]=exp(-.5*pow((log(a[i])-c)/s,2));w+=f[i]*m[i];}
  for(int i=0;i<7;i++){f[i]*=L/w;mean[i]+=f[i]/n;}
  eps+=e/n;rate(f,e,fine);
 }
 for(auto&x:fine)x/=n;
 rate(mean,eps,bulk);o.vec("subgrid",fine);o.vec("resolved",bulk);o.val("correlation",cov);
}
void parcel(Run&r,Record&o){
 int N=r.small?128:8192;D a(N),s(N),hist(40),mean,sd,count;
 double e=r.a*.3;
 for(int i=0;i<N;i++)a[i]=pow(8+.4*r.G(),2);
 for(int t=0;t<600;t++){
  double g=0,g2=0,n=0,shared=r.G(),entrain=r.U()<.03*e?1:0;
  for(int i=0;i<N;i++){
   double fluct=r.b?r.G():shared;
   double dry=entrain*(r.b?(r.U()<.2?5:0):1.);
   s[i]=.91*s[i]+.00045*fluct+.00009-.006*dry;
   if(dry>0&&r.U()<.06*dry)a[i]=0;
   if(!a[i]&&s[i]>.0025&&r.U()<.1)a[i]=1;
   if(a[i]>0)a[i]=max(0.,a[i]+200*s[i]);
   if(a[i]>0){g+=sqrt(a[i]);g2+=a[i];n++;}
  }
  if((t+1)%30==0){count.push_back(n/N);n=max(1.,n);mean.push_back(g/n);sd.push_back(sqrt(max(0.,g2/n-g*g/n/n)));}
 }
 for(auto x:a)if(x>0)hist[min(39,int(sqrt(x)))]++;
 o.vec("active",count);o.vec("meanRadius",mean);o.vec("width",sd);o.vec("radiusHistogram",hist);
}
void tipping(Run&r,Record&o){
 int n=r.small?2000:40000;double dt=.025,k=.1*r.a;D x(5,-1),threshold={1.5,3,4,3.5,3},hit(5,-1),scale={12,3,9,5,1};
 for(auto&t:threshold)t*=exp(.15*r.G());
 for(int j=0;j<n;j++){
  double temp=6.*j/n;
  D y=x;for(auto&v:y)v=clamp((v+1)*.5,0.,1.);
  D drive={-.5*y[1],y[0]+(r.b?.5:-.5)*y[2],.6*y[1],.7*y[1]+.3*y[4],-.3*y[1]};
  for(int i=0;i<5;i++){
   double h=dt/scale[i];
   x[i]+=h*(x[i]-pow(x[i],3)+.3849*temp/threshold[i]+k*drive[i])+.07*sqrt(h)*r.G();
   if(x[i]>0&&hit[i]<0)hit[i]=temp;
  }
 }
 o.vec("isolatedThreshold",threshold);o.vec("firstCrossing",hit);o.vec("end",x);
}
void storms(Run&r,Record&o){
 double delta=r.a-1;
 D number(6),starts(6),time(6);
 int years=r.small?1:64;
 for(int b=0;b<6;b++)for(int t=0;t<years*365;t++){
  double f=.5+.5*cos(2*pi*(t-230-(b>=4?182:0))/365.);
  double area=(.7+.25*(b%3))*1e7;
  int k=poisson_distribution<int>(area*f/(1e6*5)*(r.b?.07:.04))(r.rng);
  starts[b]+=k;
  while(k--){
   double v=4+3*r.U(),moist=.5+.4*r.U(),shear=5+16*r.U(),sst=26+3*f+delta;
   for(int j=1;j<=48;j++){
    moist=clamp(moist+.08*(.85-moist)+.06*r.G(),0.,1.);
    v+=.25*((.18*(sst-25)*moist-.017*shear-.1)*v-.004*v*v)+.7*r.G();
    if(v>17){number[b]++;time[b]+=j*.25;break;}
    if(v<2||r.U()<.03)break;
   }
  }
 }
 for(int i=0;i<6;i++){time[i]/=max(1.,number[i]);starts[i]/=years;number[i]/=years;}
 o.vec("annualSeeds",starts);o.vec("annualStorms",number);o.vec("delayDays",time);
}
void polymer(Run&r,Record&o){
 int N=256;bool cut=r.pc==13298;double Re=r.b?2000:600,Wi=12*pow(2.,r.a),c=.3+.3*r.U();
 D profile(N),slope(N),friction,length,savings,f(12),error;f[0]=1;
 auto solve=[&](double moment){
  double u=0,mean=0,diff=0,n=0,dy=Re/N;
  for(int i=0;i<N;i++){
   double y=(i+.5)*dy,l=.41*y*(1-exp(-y/26)),tau=1-y/Re,lo=0,hi=1;
   for(int j=0;j<24;j++){
    double s=(lo+hi)/2,w=Wi*s;
    double stress=s*(1+moment*c/(1+.01*w*w))+pow(l*s,2)/(1+moment*18*w*w/(1+w*w));
    if(stress>tau)hi=s;else lo=s;
   }
   slope[i]=lo*y;profile[i]=u+.5*dy*lo;u+=dy*lo;mean+=profile[i]/N;
   if(y>40&&y<.35*Re){diff+=pow(profile[i]-11.7*log(y)+17,2);n++;}
  }
  error.push_back(sqrt(diff/n));return 2/(mean*mean);
 };
 double baseline=solve(0);int n=cut?(r.small?20:500):1;
 for(int t=0;t<n;t++){
  double moment=0;for(int i=0;i<12;i++)moment+=f[i]*pow(.25,i);
  double drag=solve(moment);
  if(!cut||t%(n/20)==0){friction.push_back(drag);length.push_back(moment);savings.push_back(1-drag/baseline);}
  double strain=exp(.8*r.G()-.32)*sqrt(drag/baseline);
  for(int i=10;i>=0;i--){
   double p=1-exp(-.03*max(0.,strain*Wi*pow(.25,i)/20-1));
   double z=f[i]*p;f[i]-=z;f[i+1]+=z;
  }
 }
 o.val("CfNewtonian",baseline);o.val("Wi",Wi);o.val("concentration",c);o.vec("Cf",friction);o.vec("savings",savings);o.vec("lengthMoment",length);o.vec("Uplus",profile);o.vec("logSlope",slope);o.val("virkRMSE",error.back());
}
void execute(Run&r,Record&o){
 switch(r.pc){case 5905:rain(r,o);break;case 6320:parcel(r,o);break;case 1185:tipping(r,o);break;case 819:storms(r,o);break;case 13295:case 13298:polymer(r,o);break;default:throw runtime_error("unknown");}
}
