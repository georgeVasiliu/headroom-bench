#include <bits/stdc++.h>
using namespace std;
const int N=10;
using Sq=array<array<unsigned char,N>,N>;
int score(const Sq&L){
 int z=0,pos[N],p[N];
 for(int r=0;r<N;r++)for(int s=r+1;s<N;s++){
  for(int c=0;c<N;c++)pos[L[s][c]]=c;
  for(int c=0;c<N;c++)p[c]=pos[L[r][c]];
  for(int c=0;c<N;c++)if(p[c]>c && p[p[c]]==c)z++;
 }
 return z;
}
uint64_t rngstate=88172645463325252ULL;
inline uint32_t rnd(){rngstate^=rngstate<<7;rngstate^=rngstate>>9;return rngstate;}
void save(const Sq&L,string path){
 ofstream f(path);for(int r=0;r<N;r++){for(int c=0;c<N;c++)f<<(int)L[r][c]<<(c==N-1?'\n':' ');}
}
Sq load(string path){Sq L;ifstream f(path);int x;for(int r=0;r<N;r++)for(int c=0;c<N;c++){f>>x;L[r][c]=x;}return L;}
void flip(Sq&L,int r,int s,int c,int d){swap(L[r][c],L[r][d]);swap(L[s][c],L[s][d]);}
int main(int argc,char**argv){
 Sq L=load(argc>1?argv[1]:"/work/solution.txt");int cur=score(L),best=cur;Sq bestL=L;
 cerr<<"start "<<cur<<"\n";
 // Exhaustive one-intercalate switches
 int bd=0,br=0,bs=1,bc=0,bdcol=1,cnt=0;
 for(int r=0;r<N;r++)for(int s=r+1;s<N;s++)for(int c=0;c<N;c++)for(int d=c+1;d<N;d++)if(L[r][c]==L[s][d]&&L[r][d]==L[s][c]){
  cnt++;flip(L,r,s,c,d);int ns=score(L);flip(L,r,s,c,d);if(ns-cur>bd){bd=ns-cur;br=r;bs=s;bc=c;bdcol=d;}
 }
 cerr<<"intercalates "<<cnt<<" best delta "<<bd<<" at "<<br<<","<<bs<<","<<bc<<","<<bdcol<<"\n";
 int iterations=argc>2?atoi(argv[2]):10000000;
 rngstate^=argc>3?strtoull(argv[3],0,10):1;
 auto start=chrono::steady_clock::now();
 long long valid=0,acc=0;
 for(int it=1;it<=iterations;it++){
  // frequent restarts from incumbent after each annealing epoch
  int phase=(it-1)%500000;
  if(phase==0 && it>1){L=bestL;cur=best;}
  double T=8.0*pow(0.03/8.0,phase/500000.0);
  bool cyc=(rnd()%100)<20;
  int r=rnd()%N,s=rnd()%N;if(r==s)continue;if(r>s)swap(r,s);
  if(!cyc){
   int c=rnd()%N,d=rnd()%N;if(c==d)continue;if(c>d)swap(c,d);
   if(!(L[r][c]==L[s][d]&&L[r][d]==L[s][c]))continue;
   flip(L,r,s,c,d);valid++;int ns=score(L);int de=ns-cur;
   if(de>=0 || (double)rnd()/4294967296.0<exp(de/T)){cur=ns;acc++;}else flip(L,r,s,c,d);
  }else{
   int pos[N],p[N],cycid[N],nc=0;for(int c=0;c<N;c++){pos[L[s][c]]=c;cycid[c]=-1;}
   for(int c=0;c<N;c++)p[c]=pos[L[r][c]];
   for(int c=0;c<N;c++)if(cycid[c]<0){int x=c;do{cycid[x]=nc;x=p[x];}while(x!=c);nc++;}
   if(nc<2)continue;int want=rnd()%nc,len=0,cols[N];
   for(int c=0;c<N;c++)if(cycid[c]==want)cols[len++]=c;
   if(len==N)continue;
   for(int k=0;k<len;k++)swap(L[r][cols[k]],L[s][cols[k]]);
   valid++;int ns=score(L);int de=ns-cur;
   if(de>=0 || (double)rnd()/4294967296.0<exp(de/T)){cur=ns;acc++;}else for(int k=0;k<len;k++)swap(L[r][cols[k]],L[s][cols[k]]);
  }
  if(cur>best){best=cur;bestL=L;save(bestL,"/work/opt10_best.txt");cerr<<"best "<<best<<" it "<<it<<"\n";}
 }
 cerr<<"end cur "<<cur<<" best "<<best<<" valid "<<valid<<" acc "<<acc<<" secs "<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<"\n";
 save(bestL,"/work/opt10_best.txt");
}
