#define REPS 512
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
int pc,sh; bool small;
thread_local mt19937_64 rng;
inline double un(){return generate_canonical<double,53>(rng);}
inline double gauss(){return normal_distribution<double>()(rng);}
inline double sq(double x){return x*x;}
template<typename V> string arr(const V& a) {
 ostringstream o;o<<setprecision(10)<<"[";int k=0;for(auto x:a)o<<(k++?",":"")<<x;o<<"]";return o.str();
}
string run(int);
#ifndef REPS
#define REPS 128
#endif
int main(int argc,char**argv){
 if(argc<4)return 1;
 pc=atoi(argv[1]);sh=atoi(argv[2]);small=argc>4;
 int nr=small?2:REPS;
 vector<string> rows(nr);
 string out=argv[3];int finished=0;
 #pragma omp parallel for schedule(dynamic)
 for(int i=0;i<nr;i++){
  long long seed=pc*1000000000LL+sh*1000000+i;
  rng.seed(seed);
  string s=run(i);
  if(s.find(":nan")!=string::npos||s.find(":inf")!=string::npos) abort();
  #pragma omp critical
  {
   rows[i]="{\"seed\":"+to_string(seed)+","+s+"}";
   if(++finished==nr||finished%16==0){
    ofstream f(out+".tmp");f<<"{\"pc\":"<<pc<<",\"shard\":"<<sh<<",\"target\":"<<nr<<",\"replicas\":[";
    int k=0;for(auto& v:rows)if(v.size())f<<(k++?",":"")<<v;
    f<<"]}\n";f.close();if(!f||rename((out+".tmp").c_str(),out.c_str()))abort();
   }
  }
 }
}

extern "C" void dsyev_(char*,char*,int*,double*,int*,double*,double*,int*,int*);
using D=vector<double>;
D diag(D& H,int n,bool vec=false){
 int l=80*n,info;D eig(n),w(l);char a=vec?'V':'N',u='U';
 dsyev_(&a,&u,&n,H.data(),&n,eig.data(),w.data(),&l,&info);
 if(info)abort();return eig;
}
string spin(int idx){
 double ap=.1+.9*un(),az=sh==0?ap:ap*(1+.55*sh),decay=.1+10*un(),B=.05;
 D y;
 auto bit=[](int i,int k){return (i>>k&1)-.5;};
 for(int theta=0;theta<=90;theta++){
  D H(64),P(64);double a=theta*M_PI/180;
  for(int i=0;i<8;i++){
   H[i*8+i]=B*cos(a)*(bit(i,0)+bit(i,1))+az*bit(i,0)*bit(i,2);
   for(int j=0;j<2;j++)H[i*8+(i^(1<<j))]=.5*B*sin(a);
   if(bit(i,0)!=bit(i,2))H[i*8+(i^5)]=.5*ap;
   if(bit(i,0)!=bit(i,1)){P[i*8+i]=.5;P[i*8+(i^3)]=-.5;}
  }
  auto e=diag(H,8,true);double q=0;
  for(int i=0;i<8;i++)for(int j=0;j<8;j++){
   double p=0;for(int k=0;k<8;k++)for(int l=0;l<8;l++)p+=H[8*i+k]*P[k*8+l]*H[8*j+l];
   q+=.5*sq(p)/(1+sq(176.086*(e[i]-e[j])/decay));
  }
  if(q< -1e-8||q>1+1e-8)abort();y.push_back(1-q);
 }
 auto [l,h]=minmax_element(y.begin(),y.end());if(sh==0&&*h-*l>1e-8)abort();
 ostringstream o;o<<"\"aperp_mT\":"<<ap<<",\"az_mT\":"<<az<<",\"decay_per_us\":"<<decay<<",\"contrast\":"<<*h-*l<<",\"triplet\":"<<arr(y);return o.str();
}
string phonon(int idx){
 double wm=(6+13*un())*47.9924,wh=(25+43*un())*47.9924,mu=.08+.08*un();
 int n=small?14:48+16*sh;
 ostringstream o;o<<"\"wm_K\":"<<wm<<",\"wh_K\":"<<wh<<",\"mu\":"<<mu<<",\"n\":"<<n<<",\"Tc\":[";
 for(int mode=0;mode<4;mode++){
  double m=mode==1?.875:1.75,h=mode==2?.8:1.60;
  double b=mode==3?.5*wm:wm;
  auto fn=[&](double t){
   D lambda(2*n),z(n),K(n*n);
   for(int j=0;j<2*n;j++)lambda[j]=m/(1+sq(2*M_PI*t*j/b))+h/(1+sq(2*M_PI*t*j/wh));
   for(int j=0;j<n;j++){
    z[j]=2*j+1;
    for(int k=0;k<n;k++)z[j]+=lambda[abs(j-k)]-lambda[j+k+1];
   }
   for(int j=0;j<n;j++)for(int k=0;k<n;k++)K[n*j+k]=(lambda[abs(j-k)]+lambda[j+k+1]-2*mu)/sqrt(z[j]*z[k]);
   return diag(K,n).back();
  };
  double lo=1,hi=1500;
  if(fn(lo)<1||fn(hi)>1){o<<(mode?",":"")<<"null";continue;}
  for(int j=0;j<16;j++){double t=.5*(lo+hi);if(fn(t)>1)lo=t;else hi=t;}
  o<<(mode?",":"")<<.5*(lo+hi);
 }o<<"]";return o.str();
}
using V=array<double,3>;
double dot(V a,V b){return inner_product(a.begin(),a.end(),b.begin(),0.);}
V add(V a,V b,double w=1){for(int i=0;i<3;i++)a[i]+=b[i]*w;return a;}
V scale(V a,double w){for(auto&v:a)v*=w;return a;}
V unit(V a){return scale(a,1/sqrt(dot(a,a)));}
string sphere(int idx){
 int n=small?4:32+16*sh+idx%4;vector<V>x(n),g(n),old;
 for(auto&v:x)v=unit({gauss(),gauss(),gauss()});
 auto calc=[&](){
  double E=0;fill(g.begin(),g.end(),V{});
  for(int i=0;i<n;i++)for(int j=0;j<i;j++){
   V r=add(x[i],x[j],-1);double u=1/sqrt(dot(r,r));
   E+=u;g[i]=add(g[i],r,u*u*u);g[j]=add(g[j],r,-u*u*u);
  }
  return E;
 };
 double e=calc(),dt=.001,gn=0;
 for(int it=0;it<20000;it++){
  gn=0;old=x;auto d=g;
  for(int i=0;i<n;i++){d[i]=add(g[i],x[i],-dot(g[i],x[i]));gn+=dot(d[i],d[i]);}
  gn=sqrt(gn);if(gn<1e-7)break;
  for(int j=0;j<30;j++){
   for(int i=0;i<n;i++)x[i]=unit(add(old[i],d[i],dt));
   double z=calc();
   if(z<=e+1.e-14*e-.01*dt*gn*gn){e=z;dt*=1.15;break;}
   dt*=.5;
  }
 }
 e=calc();vector<V>b(2*n);
 for(int i=0;i<n;i++){
  V r=abs(x[i][0])<.9?V{1,0,0}:V{0,1,0};
  r=unit(add(r,x[i],-dot(r,x[i])));b[2*i]=r;
  auto u=x[i];b[2*i+1]={u[1]*r[2]-u[2]*r[1],u[2]*r[0]-u[0]*r[2],u[0]*r[1]-u[1]*r[0]};
 }
 int m=2*n;D H(m*m);
 for(int i=0;i<m;i++)H[m*i+i]=dot(x[i/2],g[i/2]);
 for(int i=0;i<n;i++)for(int j=0;j<i;j++){
  V r=add(x[i],x[j],-1);double u=1/sqrt(dot(r,r));
  for(int a:{2*i,2*i+1,2*j,2*j+1})for(int c:{2*i,2*i+1,2*j,2*j+1})
   H[a*m+c]+=(a/2==c/2?1:-1)*u*u*u*(3*u*u*dot(b[a],r)*dot(b[c],r)-dot(b[a],b[c]));
 }
 auto ev=diag(H,m);ev.resize(6);
 if(small&&(abs(e-6*sqrt(3./8))>1e-6||abs(ev[2])>1e-5||ev[3]<=0))abort();
 ostringstream o;o<<setprecision(15)<<"\"N\":"<<n<<",\"E\":"<<e<<",\"residual\":"<<gn<<",\"eigenvalues\":"<<arr(ev)<<",\"points\":[";
 for(int i=0;i<n;i++)o<<(i?",":"")<<arr(x[i]);o<<"]";return o.str();
}
string binodal(int idx){
 double saltbias=-2+4*un(),hydr=-2+4*un(),chi=.45+.65*un();
 int m=small?512:4096;
 ostringstream o;o<<"\"chi0\":"<<chi<<",\"selectivity\":"<<saltbias<<",\"interaction_shift\":"<<hydr<<",\"coexistence\":[";
 for(int j=0;j<=40;j++){
  double c=.02*j;D f(m+1);vector<int> hull;
  for(int k=0;k<=m;k++){
   double x=double(k)/m;
   auto logmix=[](double z){return z==0?0:z*log(z);};
   f[k]=logmix(x)/(10+20*sh)+logmix(1-x)+chi*x*(1-x);
   if(pc==544)f[k]+=saltbias*c*x*(1-x)/(1+3*c)+hydr*c*c*x*(1-x)-.25*c*log1p(3*x);
   else f[k]-=c*exp(-saltbias*x-hydr*x*(1-x));
   while(hull.size()>=2){int b=hull.back(),a=hull[hull.size()-2];if((f[b]-f[a])*(k-b)<(f[k]-f[b])*(b-a))break;hull.pop_back();}
   hull.push_back(k);
  }
  int a=0,b=0;for(int t=1;t<(int)hull.size();t++)if(hull[t]-hull[t-1]>b-a){a=hull[t-1];b=hull[t];}
  double lo=double(a)/m,hi=double(b)/m;
  o<<(j?",":"")<<"["<<c<<","<<lo<<","<<hi<<","<<exp(-saltbias*(hi-lo)-hydr*(hi*(1-hi)-lo*(1-lo)))<<"]";
 }o<<"]";return o.str();
}
string run(int i){
 if(pc==4860)return spin(i);
 if(pc==3041)return phonon(i);
 if(pc==10097)return sphere(i);
 return binodal(i);
}
