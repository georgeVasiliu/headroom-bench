#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#define N 47
#define NC (N*N)
#define MAXP 20000
static int S[8][7][2], NS;
static int NP;
static int pc[MAXP*7];
static int cellstart[NC+1];
static int cellpl[MAXP*7];
static unsigned char occ[NC];
static unsigned char fit[MAXP];
static short cnt[NC];
static int pieces[400]; static int npieces;
static int best=0;
static unsigned int rs=12345;
static inline unsigned int rnd(){ rs^=rs<<13; rs^=rs>>17; rs^=rs<<5; return rs; }
static int norm7(int c[7][2],int out[7][2]){
  int mx=99,my=99,i,j;
  for(i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}
  for(i=0;i<7;i++){out[i][0]=c[i][0]-mx;out[i][1]=c[i][1]-my;}
  for(i=0;i<7;i++)for(j=i+1;j<7;j++) if(out[j][0]<out[i][0]||(out[j][0]==out[i][0]&&out[j][1]<out[i][1])){int a=out[i][0],b=out[i][1];out[i][0]=out[j][0];out[i][1]=out[j][1];out[j][0]=a;out[j][1]=b;}
  return 0;
}
static int eq7(int a[7][2],int b[7][2]){for(int i=0;i<7;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}
static void gen(){
  int cur[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int tmp[7][2],n2[7][2]; NS=0;
  for(int r=0;r<4;r++){
    for(int i=0;i<7;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}
    for(int i=0;i<7;i++){cur[i][0]=tmp[i][0];cur[i][1]=tmp[i][1];}
    for(int m=0;m<2;m++){
      int t2[7][2];
      for(int i=0;i<7;i++){t2[i][0]= m? -cur[i][0]:cur[i][0]; t2[i][1]=cur[i][1];}
      norm7(t2,n2);
      int dup=0; for(int k=0;k<NS;k++) if(eq7(S[k],n2))dup=1;
      if(!dup){for(int i=0;i<7;i++){S[NS][i][0]=n2[i][0];S[NS][i][1]=n2[i][1];}NS++;}
    }
  }
}
static void genplacements(){
  NP=0;
  for(int s=0;s<NS;s++)for(int dy=-3;dy<N;dy++)for(int dx=-3;dx<N;dx++){
    int ok=1;
    for(int b=0;b<7;b++){int x=dx+S[s][b][0],y=dy+S[s][b][1]; if(x<0||x>=N||y<0||y>=N){ok=0;break;}}
    if(!ok)continue;
    for(int b=0;b<7;b++){int x=dx+S[s][b][0],y=dy+S[s][b][1]; pc[NP*7+b]=y*N+x;}
    NP++;
  }
  memset(cellstart,0,sizeof(int)*(NC+1));
  for(int p=0;p<NP;p++)for(int j=0;j<7;j++)cellstart[pc[p*7+j]+1]++;
  for(int c=0;c<NC;c++)cellstart[c+1]+=cellstart[c];
  static int fill[NC];
  memcpy(fill,cellstart,sizeof(int)*NC);
  for(int p=0;p<NP;p++)for(int j=0;j<7;j++){int c=pc[p*7+j];cellpl[fill[c]++]=p;}
}
static void recompute(){
  for(int p=0;p<NP;p++){int f=1;for(int j=0;j<7;j++)if(occ[pc[p*7+j]]){f=0;break;}fit[p]=f;}
  memset(cnt,0,sizeof(short)*NC);
  for(int p=0;p<NP;p++)if(fit[p])for(int j=0;j<7;j++)cnt[pc[p*7+j]]++;
}
static inline void placep(int p){
  for(int j=0;j<7;j++)occ[pc[p*7+j]]=1;
  for(int j=0;j<7;j++){int c=pc[p*7+j];
    for(int k=cellstart[c];k<cellstart[c+1];k++){int q=cellpl[k]; if(fit[q]){fit[q]=0;for(int jj=0;jj<7;jj++)cnt[pc[q*7+jj]]--;}}
  }
}

static int journal[400000]; static int jrn;
static long nodes=0, nodeLimit=1000000;
static int bestDepth=0; static int bestHoles=0;
static int path[400]; static int npath;
static int found=0;
static int empties;
static int holeBudget=4;
static void placej(int p){
  for(int j=0;j<7;j++)occ[pc[p*7+j]]=1;
  for(int j=0;j<7;j++){int c=pc[p*7+j];
    for(int k=cellstart[c];k<cellstart[c+1];k++){int q=cellpl[k]; if(fit[q]){fit[q]=0;journal[jrn++]=q;for(int jj=0;jj<7;jj++)cnt[pc[q*7+jj]]--;}}
  }
}
static void unplacej(int p,int base){
  for(int j=0;j<7;j++)occ[pc[p*7+j]]=0;
  while(jrn>base){int q=journal[--jrn];fit[q]=1;for(int jj=0;jj<7;jj++)cnt[pc[q*7+jj]]++;}
}
static void unholej(int c,int base){
  occ[c]=0;
  while(jrn>base){int q=journal[--jrn];fit[q]=1;for(int jj=0;jj<7;jj++)cnt[pc[q*7+jj]]++;}
}
static void holej(int c){
  occ[c]=1;
  for(int k=cellstart[c];k<cellstart[c+1];k++){int q=cellpl[k];if(fit[q]){fit[q]=0;journal[jrn++]=q;for(int jj=0;jj<7;jj++)cnt[pc[q*7+jj]]--;}}
}
static void saveSol(){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<npath;i++){int p=path[i];for(int j=0;j<7;j++){fprintf(f,"%d %d",pc[p*7+j]%N,pc[p*7+j]/N);if(j<6)fprintf(f," ");}fprintf(f,"\n");}
  fclose(f);
}
static int dfs(int holesUsed){
  if(++nodes>nodeLimit) return -2;
  if(empties==0){ if(holesUsed<=holeBudget){ if(npath>bestDepth){bestDepth=npath;bestHoles=holesUsed;saveSol();fprintf(stderr,"SOL %d pieces holes %d nodes %ld\n",npath,holesUsed,nodes);} if(holesUsed==holeBudget) return 1; } return 0; }
  // divisibility prune
  { int r=empties%7; if(r>holeBudget-holesUsed) return 0; }
  int bv=1<<30,bc=-1,ties=0;
  for(int c=0;c<NC;c++) if(!occ[c]){int v=cnt[c];
    if(v<bv){bv=v;bc=c;ties=1;} else if(v==bv){ties++;if((rnd()%(unsigned)ties)==0)bc=c;}}
  if(bc<0) return 0;
  if(bv==0){
    if(holesUsed>=holeBudget) return 0;
    int base=jrn; holej(bc); empties--;
    int r=dfs(holesUsed+1);
    empties++; unholej(bc,base);
    return r;
  }
  int cand[128],nc=0;
  for(int k=cellstart[bc];k<cellstart[bc+1];k++){int q=cellpl[k];if(fit[q]&&nc<128)cand[nc++]=q;}
  if(nc==0) return 0;
  // shuffle
  for(int i=nc-1;i>0;i--){int j=rnd()%(unsigned)(i+1);int t=cand[i];cand[i]=cand[j];cand[j]=t;}
  for(int i=0;i<nc;i++){int q=cand[i];
    int base=jrn; placej(q); empties-=7; path[npath++]=q;
    if(npath>bestDepth){bestDepth=npath;saveSol();}
    int r=dfs(holesUsed);
    npath--; empties+=7; unplacej(q,base);
    if(r==1) return 1; if(r==-2) return -2;
  }
  return 0;
}

static void clearall(){memset(occ,0,NC);npieces=0;recompute();}
static int chk(const char*tag){
  static unsigned char f2[MAXP]; static short c2[NC];
  memcpy(f2,fit,sizeof(fit)); memcpy(c2,cnt,sizeof(cnt));
  recompute();
  int bad=0;
  for(int p=0;p<NP;p++) if(f2[p]!=fit[p]) bad++;
  for(int c=0;c<NC;c++) if(c2[c]!=cnt[c]) bad++;
  fprintf(stderr,"%s: bad=%d\n",tag,bad);
  memcpy(fit,f2,sizeof(fit)); memcpy(cnt,c2,sizeof(cnt));
  return bad;
}
int main(){
  gen();genplacements(); rs=12345;
  fprintf(stderr,"NS=%d NP=%d\n",NS,NP);
  clearall(); chk("root");
  int placed=0; int stk[50];
  for(int t=0;t<20;t++){
    int bc=-1,bv=1<<30;
    for(int c=0;c<NC;c++) if(!occ[c]&&cnt[c]<bv){bv=cnt[c];bc=c;}
    int cand[128],nc=0;
    for(int k=cellstart[bc];k<cellstart[bc+1];k++){int q=cellpl[k];if(fit[q]&&nc<128)cand[nc++]=q;}
    fprintf(stderr,"step %d cell %d (x=%d y=%d) cnt=%d ncand=%d\n",t,bc,bc%N,bc/N,bv,nc);
    if(nc==0)break;
    int base=jrn; placej(cand[0]); empties-=7; stk[placed++]=base;
    chk("after place");
    if(t==5){ // undo all
      for(int i=placed-1;i>=0;i--){} 
    }
  }
  return 0;
}
