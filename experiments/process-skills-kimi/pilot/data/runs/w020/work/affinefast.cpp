#include <bits/stdc++.h>
using namespace std;struct P{int a,b,c;};uint64_t rs=88172645463325252ULL;inline uint32_t rnd(){rs^=rs<<7;rs^=rs>>9;return rs;}
int R[12][4]={{0,1,4,5},{2,3,6,7},{8,9,12,13},{10,11,14,15},{0,2,8,10},{1,3,9,11},{4,6,12,14},{5,7,13,15},{0,3,12,15},{1,2,13,14},{4,7,8,11},{5,6,9,10}};
int val(const array<P,16>&p,int q){auto z=R[q];auto A=p[z[0]],B=p[z[1]],C=p[z[2]],D=p[z[3]]; // 00,01,10,11
 if(A.b*B.b==C.b*D.b && A.a*B.b==5-B.a*D.b%5 /* placeholder */){}
 bool e1=(A.b*B.b%5)==(C.b*D.b%5);
 bool e2=(A.a*B.b%5)==((5-B.a)*(D.b)%5);
 bool e3=(D.a*B.b%5)==((5-C.a)*(D.b)%5);
 if(!(e1&&e2&&e3))return 25;
 bool ec=((A.c-D.c+5)%5*B.b%5)==((C.c-B.c+5)%5*D.b%5);
 return ec?125:0;
}
int score(const array<P,16>&p){int z=0;for(int q=0;q<12;q++)z+=val(p,q);return z;}
int eligible(const array<P,16>&p){int z=0;for(int q=0;q<12;q++)z+=val(p,q)!=25;return z;}
void save(const array<P,16>&p,string path){ofstream f(path);for(int u=0;u<4;u++)for(int k=0;k<5;k++){for(int v=0;v<4;v++)for(int l=0;l<5;l++){auto q=p[u*4+v];f<<5*(u^v)+(q.a*k+q.b*l+q.c)%5<<(v==3&&l==4?'\n':' ');}}}
int main(int argc,char**argv){long long its=argc>1?atoll(argv[1]):10000000;rs^=argc>2?strtoull(argv[2],0,10):1;array<P,16> start;{ifstream f("/work/affine_pars.txt");for(auto&q:start)f>>q.a>>q.b>>q.c;}auto p=start,bestp=start;int cur=score(p),best=cur,maxe=eligible(p);cerr<<"start "<<cur<<" eligible "<<maxe<<"\n";long long acc=0;
for(long long it=1;it<=its;it++){int phase=(it-1)%100000;if(phase==0){if(((it-1)/100000)%4==0){p=start;}else{for(auto&q:p){q.a=1+rnd()%4;q.b=1+rnd()%4;q.c=rnd()%5;}}cur=score(p);}double T=150.0*pow(.05/150.0,phase/100000.0);int i=rnd()%16,t=rnd()%3,v=t==2?rnd()%5:1+rnd()%4;int old=t==0?p[i].a:t==1?p[i].b:p[i].c;if(old==v)continue;if(t==0)p[i].a=v;else if(t==1)p[i].b=v;else p[i].c=v;int ns=score(p),de=ns-cur;if(de>=0||(double)rnd()/4294967296.0<exp(de/T)){cur=ns;acc++;}else{if(t==0)p[i].a=old;else if(t==1)p[i].b=old;else p[i].c=old;}int e=eligible(p);if(e>maxe){maxe=e;cerr<<"eligible "<<maxe<<" score "<<cur<<" it "<<it<<"\n";}if(cur>best){best=cur;bestp=p;save(p,"/work/affinefast_best.txt");cerr<<"BEST "<<best<<" eligible "<<e<<" it "<<it<<"\n";}}
save(bestp,"/work/affinefast_best.txt");cerr<<"done best "<<best<<" maxe "<<maxe<<" acc "<<acc<<"\n";}
