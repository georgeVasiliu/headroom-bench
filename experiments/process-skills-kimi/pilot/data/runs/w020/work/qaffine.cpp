#include <bits/stdc++.h>
using namespace std;struct P{int a,b,c;};uint64_t rs=88172645463325252ULL;inline uint32_t rnd(){rs^=rs<<7;rs^=rs>>9;return rs;}
int R[12][4]={{0,1,4,5},{2,3,6,7},{8,9,12,13},{10,11,14,15},{0,2,8,10},{1,3,9,11},{4,6,12,14},{5,7,13,15},{0,3,12,15},{1,2,13,14},{4,7,8,11},{5,6,9,10}};
int Q[5][5]={{0,1,2,3,4},{1,0,3,4,2},{2,3,4,0,1},{3,4,1,2,0},{4,2,0,1,3}};
inline int bv(const P&p,int k,int l){return (Q[p.a*k%5][p.b*l%5]+p.c)%5;}
int rval(const array<P,16>&p,int q){auto z=R[q];auto A=p[z[0]],B=p[z[1]],C=p[z[2]],D=p[z[3]];int ans=0;
 for(int k=0;k<5;k++)for(int h=0;h<5;h++){int pos[5];for(int l=0;l<5;l++)pos[bv(D,h,l)]=l;for(int l=0;l<5;l++){int ll=pos[bv(A,k,l)];if(bv(B,k,ll)==bv(C,h,l))ans++;}}
 return ans;}
int cross(const array<P,16>&p){int z=0;for(int q=0;q<12;q++)z+=rval(p,q);return z;}
void save(const array<P,16>&p,string path){ofstream f(path);for(int u=0;u<4;u++)for(int k=0;k<5;k++){for(int v=0;v<4;v++)for(int l=0;l<5;l++)f<<5*(u^v)+bv(p[u*4+v],k,l)<<(v==3&&l==4?'\n':' ');}}
int main(int argc,char**argv){long long its=argc>1?atoll(argv[1]):1000000;rs^=argc>2?strtoull(argv[2],0,10):1;array<P,16>start;{ifstream f("/work/affine_best_pars.txt");for(auto&q:start)f>>q.a>>q.b>>q.c;}auto p=start,bestp=start;int cur=cross(p)+64,best=cur;cerr<<"start "<<cur<<" cross "<<cur-64<<"\n";long long acc=0;
 for(long long it=1;it<=its;it++){int phase=(it-1)%100000;if(phase==0){if(((it-1)/100000)%3==0)p=start;else if(((it-1)/100000)%3==1)p=bestp;else for(auto&q:p){q.a=1+rnd()%4;q.b=1+rnd()%4;q.c=rnd()%5;}cur=cross(p)+64;}double T=100.0*pow(.05/100.0,phase/100000.0);int i=rnd()%16,t=rnd()%3,v=t==2?rnd()%5:1+rnd()%4;int old=t==0?p[i].a:t==1?p[i].b:p[i].c;if(old==v)continue;if(t==0)p[i].a=v;else if(t==1)p[i].b=v;else p[i].c=v;int ns=cross(p)+64,de=ns-cur;if(de>=0||(double)rnd()/4294967296.0<exp(de/T)){cur=ns;acc++;}else{if(t==0)p[i].a=old;else if(t==1)p[i].b=old;else p[i].c=old;}if(cur>best){best=cur;bestp=p;save(p,"/work/qaffine_best.txt");cerr<<"BEST "<<best<<" it "<<it<<"\n";}if(it%500000==0)cerr<<"it "<<it<<" cur "<<cur<<" best "<<best<<" acc "<<acc<<"\n";}
save(bestp,"/work/qaffine_best.txt");cerr<<"done "<<best<<" acc "<<acc<<"\n";}
