#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <time.h>
static int DX=7,DY=8,DZ=9,N;
static int dim[3];
static inline int vid(int x,int y,int z){return (x*DY+y)*DZ+z;}
static inline void dec(int v,int*c){c[0]=v/(DY*DZ);c[1]=(v/DZ)%DY;c[2]=v%DZ;}
#define MAXN 1024
static int nb[3][MAXN][2];
static char inpath[MAXN];
static int path[MAXN],bestpath[MAXN];
static int m=0,bestlen=0;
static long nodes,nodebudget;
static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long rnd(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static void build(){N=DX*DY*DZ;dim[0]=DX;dim[1]=DY;dim[2]=DZ;for(int v=0;v<N;v++){int c[3];dec(v,c);for(int k=0;k<3;k++){int t=c[k];c[k]=(t+1)%dim[k];nb[k][v][0]=vid(c[0],c[1],c[2]);c[k]=(t-1+dim[k])%dim[k];nb[k][v][1]=vid(c[0],c[1],c[2]);c[k]=t;}}}
static inline int validFree(int v,int prev){ // v can be appended after prev, all other nbrs not inpath
 if(inpath[v])return 0;
 for(int k=0;k<3;k++)for(int e=0;e<2;e++){int u=nb[k][v][e];if(u!=prev&&inpath[u])return 0;}
 return 1;
}
static int onwards(int v,int prev){
 int cnt=0;
 for(int k=0;k<3;k++)for(int e=0;e<2;e++){int u=nb[k][v][e];if(u!=prev&&validFree(u,v))cnt++;}
 return cnt;
}
static void save(void){
 FILE*f=fopen("/work/c/best.txt","w");
 for(int i=0;i<bestlen;i++){int c[3];dec(bestpath[i],c);fprintf(f,"%d %d %d\n",c[0],c[1],c[2]);}
 fclose(f);
}
/* window repair */
static int wi,wj,wto,wbase; /* base = wi (prefix length), wto = P[wj+1] */
static int bestgain,bestd;
static int savedSeg[MAXN];
static void wdfs(int d){
 int v=path[wi-1+d],prev=(d>0)?path[wi-2+d]:-1;
 int adjTo=0;
 for(int k=0;k<3;k++)for(int e=0;e<2;e++)if(nb[k][v][e]==wto)adjTo=1;
 if(d>0&&adjTo){
  int g=d-(wj-wi+1);
  if(g>bestgain){bestgain=g;bestd=d;memcpy(savedSeg,path+wi,sizeof(int)*d);}
 }
 if(adjTo)return;
 if(nodes++>nodebudget)return;
 int cand[6],cn=0;
 for(int k=0;k<3;k++)for(int e=0;e<2;e++){int u=nb[k][v][e];if(u==wto||inpath[u])continue;
  int bad=0;
  for(int k2=0;k2<3&&!bad;k2++)for(int e2=0;e2<2;e2++){int w=nb[k2][u][e2];if(w!=v&&w!=wto&&inpath[w]){bad=1;break;}}
  if(!bad)cand[cn++]=u;}
 for(int i=cn-1;i>0;i--){int j=rnd()%(i+1);int t=cand[i];cand[i]=cand[j];cand[j]=t;}
 int sc[6];
 for(int i=0;i<cn;i++)sc[i]=onwards(cand[i],v);
 for(int i=1;i<cn;i++){int t=cand[i],s=sc[i],j=i-1;while(j>=0&&sc[j]>s){cand[j+1]=cand[j];sc[j+1]=sc[j];j--;}cand[j+1]=t;sc[j+1]=s;}
 for(int i=0;i<cn;i++){
  path[wi+d]=cand[i];inpath[cand[i]]=1;
  wdfs(d+1);
  inpath[cand[i]]=0;
  if(nodes>nodebudget)return;
 }
}
/* suffix extension dfs from current end */
static int extbest,extbestd;
static int extSeg[MAXN];
static void edfs(int d){
 if(m+d>extbest){extbest=m+d;extbestd=d;memcpy(extSeg,path+m,sizeof(int)*d);}
 if(nodes++>nodebudget)return;
 int v=path[m-1+d],prev=(d>0)?path[m-2+d]:-1;
 int cand[6],cn=0;
 for(int k=0;k<3;k++)for(int e=0;e<2;e++){int u=nb[k][v][e];if(validFree(u,v))cand[cn++]=u;}
 for(int i=cn-1;i>0;i--){int j=rnd()%(i+1);int t=cand[i];cand[i]=cand[j];cand[j]=t;}
 int sc[6];
 for(int i=0;i<cn;i++)sc[i]=onwards(cand[i],v);
 for(int i=1;i<cn;i++){int t=cand[i],s=sc[i],j=i-1;while(j>=0&&sc[j]>s){cand[j+1]=cand[j];sc[j+1]=sc[j];j--;}cand[j+1]=t;sc[j+1]=s;}
 for(int i=0;i<cn;i++){
  path[m+d]=cand[i];inpath[cand[i]]=1;
  edfs(d+1);
  inpath[cand[i]]=0;
  if(nodes>nodebudget)return;
 }
}

static void rebuild(){memset(inpath,0,sizeof(char)*N);for(int t=0;t<m;t++)inpath[path[t]]=1;}
static int checkpath(){
 memset(inpath,0,sizeof(char)*N);
 for(int t=0;t<m;t++){ if(inpath[path[t]]){fprintf(stderr,"DUP at %d and %d m=%d\n",t,0,m);return 0;} inpath[path[t]]=1;}
 for(int t=0;t<m;t++){
  int cnt=0;
  for(int k=0;k<3;k++)for(int e=0;e<2;e++){int u=nb[k][path[t]][e];if(inpath[u])cnt++;}
  int need=2; if(t==0||t==m-1)need=1;
  if(cnt!=need){fprintf(stderr,"DEG %d cnt=%d need=%d m=%d\n",t,cnt,need,m);return 0;}
  if(t+1<m){int adj=0;for(int k=0;k<3;k++)for(int e=0;e<2;e++)if(nb[k][path[t]][e]==path[t+1])adj=1;if(!adj){fprintf(stderr,"NOTADJ %d m=%d\n",t,m);return 0;}}
 }
 return 1;
}
static void tryImproveBest(){
 if(m>bestlen){ if(!checkpath()){fprintf(stderr,"INVALID PATH at m=%d bestlen=%d\n",m,bestlen);exit(1);}bestlen=m;memcpy(bestpath,path,sizeof(int)*m);save();}
}
int main(int argc,char**argv){
 DX=argc>1?atoi(argv[1]):7;DY=argc>2?atoi(argv[2]):8;DZ=argc>3?atoi(argv[3]):9;
 double tlimit=argc>4?atof(argv[4]):30.0;
 nodebudget=argc>5?atol(argv[5]):20000;
 rngstate=argc>6?strtoull(argv[6],0,10):88172645463325252ULL;
 build();
 { FILE*g=fopen("/work/c/best.txt","r"); if(g){ int x,y,z,m2=0; memset(inpath,0,sizeof(char)*N);
   while(fscanf(g,"%d %d %d",&x,&y,&z)==3){ path[m2++]=vid(x,y,z); }
   fclose(g);
   int ok=1; for(int t=0;t<m2;t++){ if(inpath[path[t]])ok=0; inpath[path[t]]=1; }
   for(int t=0;t+1<m2&&ok;t++){ int adj=0; for(int k=0;k<3;k++)for(int e=0;e<2;e++) if(nb[k][path[t]][e]==path[t+1])adj=1; if(!adj)ok=0; }
   for(int t=0;t<m2&&ok;t++){ int cnt=0; for(int k=0;k<3;k++)for(int e=0;e<2;e++){int u=nb[k][path[t]][e]; if(inpath[u])cnt++;}
     int need=(t==0||t==m2-1)?1:2; if(cnt!=need)ok=0; }
   if(ok&&m2>0){ m=m2; bestlen=m2; memcpy(bestpath,path,sizeof(int)*m2); fprintf(stderr,"loaded best=%d\n",m2);} else fprintf(stderr,"load failed\n");
 } }
 clock_t t0=clock();
 long restarts=0;
 while((double)(clock()-t0)/CLOCKS_PER_SEC<tlimit*0.12){
  memset(inpath,0,sizeof(char)*N);
  int v=rnd()%N;path[0]=v;inpath[v]=1;m=1;nodes=0;extbest=1;extbestd=0;
  edfs(0);
  memcpy(path+m,extSeg,sizeof(int)*extbestd);for(int i=0;i<extbestd;i++)inpath[extSeg[i]]=1;
  m=extbest;tryImproveBest();restarts++;
 }
 fprintf(stderr,"init best=%d restarts=%ld t=%f\n",bestlen,restarts,(double)(clock()-t0)/CLOCKS_PER_SEC);
 long it=0,acc=0; static int curSave[MAXN]; int curLen;
 while((double)(clock()-t0)/CLOCKS_PER_SEC<tlimit){
  it++;
  rebuild();
  if(m<10){ memcpy(path,bestpath,sizeof(int)*bestlen); m=bestlen; memset(inpath,0,sizeof(char)*N); for(int t=0;t<m;t++)inpath[path[t]]=1; }
  curLen=m; memcpy(curSave,path,sizeof(int)*m);
  int mode=rnd()%10;
  if(mode<3){
   int lo=m-100; if(lo<1)lo=1;
   int i=lo+rnd()%(m-lo+1); if(i<1)i=1; if(i>m-1)i=m-1;
   for(int t=i;t<m;t++)inpath[path[t]]=0;
   m=i; extbest=m;extbestd=0;nodes=0;edfs(0);
   memcpy(path+m,extSeg,sizeof(int)*extbestd);for(int t=0;t<extbestd;t++)inpath[extSeg[t]]=1;
   m=extbest;
  } else {
   int w=1+rnd()%60;
   if(m<w+4){ memcpy(path,curSave,sizeof(int)*curLen); m=curLen; continue; }
   int i=1+rnd()%(m-w-2);
   int j=i+w-1;
   static int winSave[MAXN],sufSave[MAXN];
   int wlen=j-i+1,slen=m-j-1;
   memcpy(winSave,path+i,sizeof(int)*wlen);
   memcpy(sufSave,path+j+1,sizeof(int)*slen);
   for(int t=0;t<wlen;t++)inpath[winSave[t]]=0;
   wi=i;wj=j;wto=sufSave[0];bestgain=-1000;bestd=0;nodes=0;
   wdfs(0);
   for(int t=0;t<wlen;t++)inpath[winSave[t]]=1;
   if(bestgain>0||(bestgain==0&&(rnd()%2)==0)){
    memcpy(path+i,savedSeg,sizeof(int)*bestd);
    memcpy(path+i+bestd,sufSave,sizeof(int)*slen);
    m=i+bestd+slen;acc++;
   } else { memcpy(path,curSave,sizeof(int)*curLen); m=curLen; }
  }
  if(m>curLen){ tryImproveBest(); }
  else if(m==curLen){ tryImproveBest(); }
  else {
   /* worse: accept with small prob, else rollback */
   if((rnd()%8)==0){ }
   else { memcpy(path,curSave,sizeof(int)*curLen); m=curLen;
          memset(inpath,0,sizeof(char)*N); for(int t=0;t<m;t++)inpath[path[t]]=1; }
  }
  if((it&0xFFFFF)==0) fprintf(stderr,"it=%ld acc=%ld cur=%d best=%d t=%f\n",it,acc,m,bestlen,(double)(clock()-t0)/CLOCKS_PER_SEC);
 }
 fprintf(stderr,"iters=%ld acc=%ld best=%d t=%f\n",it,acc,bestlen,(double)(clock()-t0)/CLOCKS_PER_SEC);
 printf("best=%d\n",bestlen);
 return 0;
}
