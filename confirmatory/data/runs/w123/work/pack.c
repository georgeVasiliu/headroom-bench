#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define NB 47
#define NCELL 2209
#define MAXP 340
#define MAXR 26000
#define MAXC 1200
#define MAXNODES (MAXR*7+MAXC+10)
int ORN[8][7][2]; int NOR=0;
int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
void sortpts(int t[7][2]){for(int a=0;a<7;a++)for(int b=a+1;b<7;b++)if(t[b][0]<t[a][0]||(t[b][0]==t[a][0]&&t[b][1]<t[a][1])){int a0=t[a][0],a1=t[a][1];t[a][0]=t[b][0];t[a][1]=t[b][1];t[b][0]=a0;t[b][1]=a1;}}
void normshp(int c[7][2],int out[7][2]){int mx=100,my=100;for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}int t[7][2];for(int i=0;i<7;i++){t[i][0]=c[i][0]-mx;t[i][1]=c[i][1]-my;}sortpts(t);for(int i=0;i<7;i++){out[i][0]=t[i][0];out[i][1]=t[i][1];}}
int same(int a[7][2],int b[7][2]){for(int i=0;i<7;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}
void genorients(){int cur[7][2],t[7][2],n[7][2];for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
 for(int r=0;r<4;r++){for(int i=0;i<7;i++){t[i][0]=cur[i][1];t[i][1]=-cur[i][0];}for(int i=0;i<7;i++){cur[i][0]=t[i][0];cur[i][1]=t[i][1];}
  for(int m=0;m<2;m++){int s[7][2];for(int i=0;i<7;i++){s[i][0]=m?-cur[i][0]:cur[i][0];s[i][1]=cur[i][1];}normshp(s,n);
   int dup=0;for(int k=0;k<NOR;k++)if(same(ORN[k],n)){dup=1;break;}
   if(!dup){for(int i=0;i<7;i++){ORN[NOR][i][0]=n[i][0];ORN[NOR][i][1]=n[i][1];}NOR++;}}}}

int bd[NB][NB];
int po[MAXP],pdx[MAXP],pdy[MAXP]; int np=0;
int gbest=0;
clock_t T0; double TLIM;
static double now(){return (double)(clock()-T0)/CLOCKS_PER_SEC;}
int fits(int o,int dx,int dy){for(int k=0;k<7;k++){int x=dx+ORN[o][k][0],y=dy+ORN[o][k][1];if(x<0||y<0||x>=NB||y>=NB)return 0;if(bd[x][y]>=0)return 0;}return 1;}
void doplace(int o,int dx,int dy){int id=np;po[np]=o;pdx[np]=dx;pdy[np]=dy;np++;for(int k=0;k<7;k++)bd[dx+ORN[o][k][0]][dy+ORN[o][k][1]]=id;}
void clearboard(){for(int x=0;x<NB;x++)for(int y=0;y<NB;y++)bd[x][y]=-1;np=0;}


void rebuild(){
  int mp[MAXP]; for(int i=0;i<MAXP;i++)mp[i]=-1;
  int no[MAXP],nx[MAXP],ny[MAXP]; int newn=0;
  for(int x=0;x<NB;x++)for(int y=0;y<NB;y++){int id=bd[x][y]; if(id>=0){ if(mp[id]<0){mp[id]=newn;no[newn]=po[id];nx[newn]=pdx[id];ny[newn]=pdy[id];newn++;} bd[x][y]=mp[id]; }}
  np=newn; for(int i=0;i<newn;i++){po[i]=no[i];pdx[i]=nx[i];pdy[i]=ny[i];}
}

int savefile(const char*fn){
  FILE*f=fopen(fn,"w"); if(!f)return 0;
  for(int i=0;i<np;i++){int o=po[i];for(int k=0;k<7;k++)fprintf(f,"%d %d ",pdx[i]+ORN[o][k][0],pdy[i]+ORN[o][k][1]);fprintf(f,"\n");}
  fclose(f);return 1;}

int greedy(int mode){
  clearboard();
  if(mode==0){
    int ord[NCELL],nc=0;
    for(int x=0;x<NB;x++)for(int y=0;y<NB;y++)ord[nc++]=x*NB+y;
    for(int i=nc-1;i>0;i--){int j=rand()%(i+1);int t=ord[i];ord[i]=ord[j];ord[j]=t;}
    int cand[64][3];
    for(int t=0;t<nc;t++){
      int x=ord[t]/NB,y=ord[t]%NB; if(bd[x][y]>=0)continue;
      int ncand=0;
      for(int o=0;o<NOR;o++)for(int k=0;k<7;k++){int dx=x-ORN[o][k][0],dy=y-ORN[o][k][1];
        if(fits(o,dx,dy)){cand[ncand][0]=o;cand[ncand][1]=dx;cand[ncand][2]=dy;ncand++;}}
      if(ncand>0){int c=rand()%ncand;doplace(cand[c][0],cand[c][1],cand[c][2]);}
    }
    return np;
  }
  /* mode 1: most-constrained-cell greedy */
  char dead[NB][NB]; memset(dead,0,sizeof dead);
  for(;;){
    int bcell=-1,bcnt=1<<30;
    for(int x=0;x<NB;x++)for(int y=0;y<NB;y++){
      if(bd[x][y]>=0||dead[x][y])continue;
      int cnt=0;
      for(int o=0;o<NOR&&cnt<bcnt;o++)for(int k=0;k<7&&cnt<bcnt;k++){int dx=x-ORN[o][k][0],dy=y-ORN[o][k][1];if(fits(o,dx,dy))cnt++;}
      if(cnt<bcnt){bcnt=cnt;bcell=x*NB+y;if(cnt==0)goto done_scan;}
    }
    done_scan:
    if(bcell<0)break;
    if(bcnt==0){dead[bcell/NB][bcell%NB]=1;continue;}
    int x=bcell/NB,y=bcell%NB;
    int cand[64][3],ncand=0;
    for(int o=0;o<NOR;o++)for(int k=0;k<7;k++){int dx=x-ORN[o][k][0],dy=y-ORN[o][k][1];
      if(fits(o,dx,dy)){cand[ncand][0]=o;cand[ncand][1]=dx;cand[ncand][2]=dy;ncand++;}}
    int c=rand()%ncand; doplace(cand[c][0],cand[c][1],cand[c][2]);
  }
  return np;
}

/* ---- region repair ---- */
int rmap[NB][NB]; int rn; int rcx[MAXC],rcy[MAXC]; int rx0,rx1,ry0,ry1;
int L[MAXNODES],R[MAXNODES],U[MAXNODES],D[MAXNODES],COL[MAXNODES],ROW[MAXNODES],SZ[MAXC];
int nodes; int rowcells[MAXR][7]; int rowinfo[MAXR][3]; int nrows;
int chosen[MAXR],nchosen,allowance; long long nodecount,nodelimit; int abortflag,solfound;
int sol_rows[MAXR],sol_n; int solp[400][3];
void init_dlx(){nodes=rn+1;for(int i=0;i<=rn;i++){L[i]=i-1;R[i]=i+1;U[i]=i;D[i]=i;SZ[i]=0;COL[i]=i;}L[0]=rn;R[rn]=0;}
void addrow(int rid){int first=nodes;for(int k=0;k<7;k++){int c=1+rowcells[rid][k];int nd=nodes++;COL[nd]=c;ROW[nd]=rid;
 U[nd]=U[c];D[nd]=c;D[U[c]]=nd;U[c]=nd;SZ[c]++;
 if(k==0){L[nd]=nd;R[nd]=nd;}else{L[nd]=L[first];R[nd]=first;R[L[first]]=nd;L[first]=nd;}}}
void cover(int c){L[R[c]]=L[c];R[L[c]]=R[c];for(int i=D[c];i!=c;i=D[i])for(int j=R[i];j!=i;j=R[j]){U[D[j]]=U[j];D[U[j]]=D[j];SZ[COL[j]]--;}}
void uncover(int c){for(int i=U[c];i!=c;i=U[i])for(int j=L[i];j!=i;j=L[j]){SZ[COL[j]]++;U[D[j]]=j;D[U[j]]=j;}L[R[c]]=c;R[L[c]]=c;}
int search(){
  if(++nodecount>nodelimit){abortflag=1;return -1;}
  if(R[0]==0){sol_n=nchosen;for(int i=0;i<nchosen;i++)sol_rows[i]=chosen[i];solfound=1;return 0;}
  int best=-1,bs=1<<30,nb=0,cands[64];
  for(int c=R[0];c;c=R[c]){int s=SZ[c];if(s<bs){bs=s;best=c;nb=0;cands[nb++]=c;}else if(s==bs&&nb<64)cands[nb++]=c;}
  int c=(nb>1)?cands[rand()%nb]:best;
  if(bs==0){if(allowance==0)return -1;allowance--;cover(c);int r=search();uncover(c);allowance++;return r;}
  for(int i=D[c];i!=c;i=D[i]){
    chosen[nchosen++]=ROW[i];
    cover(c);
    for(int j=R[i];j!=i;j=R[j])cover(COL[j]);
    if(search()==0)return 0;
    for(int j=L[i];j!=i;j=L[j])uncover(COL[j]);
    uncover(c);
    nchosen--;
    if(abortflag)return -1;
  }
  if(allowance>0){allowance--;cover(c);int r=search();uncover(c);allowance++;if(r==0)return 0;}
  return -1;
}
/* try to tile region leaving exactly r cells uncovered; returns 1 if found */
int try_region(int r,long long nodelim){
  nrows=0;
  for(int o=0;o<NOR;o++){
    for(int dx=rx0-3;dx<=rx1+1;dx++)for(int dy=ry0-3;dy<=ry1+1;dy++){
      int ok=1,cc[7];
      for(int k=0;k<7;k++){int x=dx+ORN[o][k][0],y=dy+ORN[o][k][1];if(x<0||y<0||x>=NB||y>=NB){ok=0;break;}int id=rmap[x][y];if(id<0){ok=0;break;}cc[k]=id;}
      if(ok){if(nrows>=MAXR){ok=0;}else{for(int k=0;k<7;k++)rowcells[nrows][k]=cc[k];rowinfo[nrows][0]=o;rowinfo[nrows][1]=dx;rowinfo[nrows][2]=dy;nrows++;}}
    }
  }
  for(int i=nrows-1;i>0;i--){int j=rand()%(i+1);for(int k=0;k<7;k++){int t=rowcells[i][k];rowcells[i][k]=rowcells[j][k];rowcells[j][k]=t;}for(int k=0;k<3;k++){int t=rowinfo[i][k];rowinfo[i][k]=rowinfo[j][k];rowinfo[j][k]=t;}}
  init_dlx();
  for(int i=0;i<nrows;i++)addrow(i);
  allowance=r;nodecount=0;nchosen=0;solfound=0;abortflag=0;nodelimit=nodelim;
  search();
  if(solfound){for(int i=0;i<sol_n;i++){int rid=sol_rows[i];for(int k=0;k<3;k++)solp[i][k]=rowinfo[rid][k];}}
  return solfound;
}

int loadfile(const char*fn){
  FILE*f=fopen(fn,"r"); if(!f)return 0; clearboard();
  char line[4096];
  while(fgets(line,sizeof line,f)){
    int v[14],k=0; char*p=line;
    while(k<14){while(*p==' '||*p=='\t')p++; if(*p<'0'||*p>'9')break; v[k++]=strtol(p,&p,10);}
    if(k<14)continue;
    int cs[7][2]; for(int i=0;i<7;i++){cs[i][0]=v[2*i];cs[i][1]=v[2*i+1];}
    int mx=100,my=100; for(int i=0;i<7;i++){if(cs[i][0]<mx)mx=cs[i][0];if(cs[i][1]<my)my=cs[i][1];}
    int nn[7][2]; for(int i=0;i<7;i++){nn[i][0]=cs[i][0]-mx;nn[i][1]=cs[i][1]-my;}
    sortpts(nn);
    int found=-1;
    for(int o=0;o<NOR;o++)if(same(ORN[o],nn)){found=o;break;}
    if(found<0){fclose(f);return 0;}
    if(!fits(found,mx,my)){fclose(f);return 0;}
    doplace(found,mx,my);
  }
  fclose(f);return 1;
}

int check(){
  int cnt[MAXP]; memset(cnt,0,sizeof cnt);
  for(int x=0;x<NB;x++)for(int y=0;y<NB;y++){int id=bd[x][y];if(id>=0){if(id>=np)return -1000;cnt[id]++;}}
  for(int i=0;i<np;i++){if(cnt[i]==0)return -2000-i;if(cnt[i]!=7)return -3000-i;}
  return np;
}
int main(int argc,char**argv){
  const char* inf=argv[1]; const char* outf=argv[2]; TLIM=atof(argv[3]); unsigned seed=atoi(argv[4]);
  srand(seed); genorients();
  T0=clock();
  if(strcmp(inf,"-")!=0){ if(!loadfile(inf)){printf("LOADFAIL\n");return 1;} }
  else {
    int best=-1;
    for(int t=0;t<120;t++){int c=greedy(t%2); if(c>best){best=c;savefile("/tmp/g.bin");}}
    loadfile("/tmp/g.bin");
  }
  gbest=np; printf("init %d (holes %d) t=%.2f\n",np,NCELL-7*np,now()); fflush(stdout);
  savefile(outf);
  int iters=0, since=0;
  while(now()<TLIM){
    iters++;
    if(getenv("CHK")){int c=check();if(c!=np){printf("CORRUPT it=%d check=%d np=%d\n",iters,c,np);fflush(stdout);return 1;}}
    int s=8+rand()%9; /* window size 8..16 */
    int wx,wy;
    if(rand()%100<75){
      /* center on a random hole */
      int tries=0,hx=-1,hy=-1;
      while(tries++<200){int x=rand()%NB,y=rand()%NB;if(bd[x][y]<0){hx=x;hy=y;break;}}
      if(hx<0){wx=rand()%(NB-s+1);wy=rand()%(NB-s+1);}
      else {wx=hx-s/2;wy=hy-s/2;}
    } else {wx=rand()%(NB-s+1);wy=rand()%(NB-s+1);}
    if(wx<0)wx=0; if(wy<0)wy=0; if(wx>NB-s)wx=NB-s; if(wy>NB-s)wy=NB-s;
    int rem[MAXP],nrem=0; int seen[MAXP]; memset(seen,0,sizeof(int)*np);
    int h=0;
    for(int x=wx;x<wx+s;x++)for(int y=wy;y<wy+s;y++){int id=bd[x][y];
      if(id>=0){ if(!seen[id]){seen[id]=1;rem[nrem++]=id;} } else h++; }
    if(nrem==0)continue;
    int savo[MAXP],savx[MAXP],savy[MAXP];
    for(int i=0;i<nrem;i++){int id=rem[i];savo[i]=po[id];savx[i]=pdx[id];savy[i]=pdy[id];}
    for(int i=0;i<nrem;i++){int o=savo[i],dx=savx[i],dy=savy[i];for(int k=0;k<7;k++)bd[dx+ORN[o][k][0]][dy+ORN[o][k][1]]=-1;}
    rebuild();
    if(h<7){ for(int i=0;i<nrem;i++)doplace(savo[i],savx[i],savy[i]); continue; }
    for(int x=0;x<NB;x++)for(int y=0;y<NB;y++)rmap[x][y]=-1;
    rn=0;
    for(int i=0;i<nrem;i++){int o=savo[i],dx=savx[i],dy=savy[i];for(int k=0;k<7;k++){int x=dx+ORN[o][k][0],y=dy+ORN[o][k][1];if(rmap[x][y]<0){rmap[x][y]=rn;rcx[rn]=x;rcy[rn]=y;rn++;}}}
    for(int x=wx;x<wx+s;x++)for(int y=wy;y<wy+s;y++){if(bd[x][y]<0&&rmap[x][y]<0){rmap[x][y]=rn;rcx[rn]=x;rcy[rn]=y;rn++;}}
    if(rn>MAXC-1){ for(int i=0;i<nrem;i++)doplace(savo[i],savx[i],savy[i]); continue; }
    rx0=NB;ry0=NB;rx1=-1;ry1=-1;
    for(int i=0;i<rn;i++){if(rcx[i]<rx0)rx0=rcx[i];if(rcx[i]>rx1)rx1=rcx[i];if(rcy[i]<ry0)ry0=rcy[i];if(rcy[i]>ry1)ry1=rcy[i];}
    int gain=0;
    if(try_region(h-7,30000)){
      gain=1;
      int bestun=rn-7*sol_n;
      while(bestun>=7){
        if(!try_region(bestun-7,12000))break;
        int u2=rn-7*sol_n;
        if(u2>=bestun)break;
        bestun=u2;
      }
    }
    if(gain){
      for(int i=0;i<sol_n;i++)doplace(solp[i][0],solp[i][1],solp[i][2]);
      if(np>gbest){gbest=np;printf("improve %d (holes %d) t=%.2f it=%d\n",np,NCELL-7*np,now(),iters);fflush(stdout);savefile(outf);since=0;}
    } else {
      for(int i=0;i<nrem;i++)doplace(savo[i],savx[i],savy[i]);
      since++;
    }
  }
  printf("final %d holes %d iters %d t=%.2f\n",np,NCELL-7*np,iters,now());
  savefile(outf);
  return 0;
}
