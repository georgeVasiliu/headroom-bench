#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define NC (N*N)
#define MAXPL 20000
static unsigned long long rngstate=12345;
static inline unsigned long long xr(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline int rnd(int m){return (int)(xr()%(unsigned long long)m);}
static int pcell[MAXPL][7]; static int np=0;
static int cellstart[NC+1]; static int *celllist;
static int shapes[8][7][2]; static int nshapes=0;
static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static void normshape(int s[7][2]){int mx=s[0][0],my=s[0][1];for(int i=1;i<7;i++){if(s[i][0]<mx)mx=s[i][0];if(s[i][1]<my)my=s[i][1];}for(int i=0;i<7;i++){s[i][0]-=mx;s[i][1]-=my;}}
static void sortshape(int s[7][2]){for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){if(s[j][0]<s[i][0]||(s[j][0]==s[i][0]&&s[j][1]<s[i][1])){int a=s[i][0],b=s[i][1];s[i][0]=s[j][0];s[i][1]=s[j][1];s[j][0]=a;s[j][1]=b;}}}
static int eqshape(int a[7][2],int b[7][2]){for(int i=0;i<7;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}
static void addshape(int s[7][2]){int t[7][2];memcpy(t,s,sizeof(t));normshape(t);sortshape(t);for(int i=0;i<nshapes;i++){int u[7][2];memcpy(u,shapes[i],sizeof(u));sortshape(u);if(eqshape(t,u))return;}memcpy(shapes[nshapes],t,sizeof(t));nshapes++;}
static void buildshapes(){int cur[7][2];memcpy(cur,base,sizeof(cur));for(int r=0;r<4;r++){for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1];cur[i][0]=y;cur[i][1]=-x;}addshape(cur);int m[7][2];for(int i=0;i<7;i++){m[i][0]=-cur[i][0];m[i][1]=cur[i][1];}addshape(m);}}
static void buildplacements(){np=0;for(int si=0;si<nshapes;si++){int w=0,h=0;for(int i=0;i<7;i++){if(shapes[si][i][0]>w)w=shapes[si][i][0];if(shapes[si][i][1]>h)h=shapes[si][i][1];}for(int dx=0;dx+w<N;dx++)for(int dy=0;dy+h<N;dy++){for(int i=0;i<7;i++)pcell[np][i]=(shapes[si][i][0]+dx)+(shapes[si][i][1]+dy)*N;np++;}}
for(int c=0;c<=NC;c++)cellstart[c]=0;for(int p=0;p<np;p++)for(int i=0;i<7;i++)cellstart[pcell[p][i]+1]++;for(int c=0;c<NC;c++)cellstart[c+1]+=cellstart[c];
celllist=malloc(sizeof(int)*cellstart[NC]);int*fill=malloc(sizeof(int)*NC);memcpy(fill,cellstart,sizeof(int)*NC);for(int p=0;p<np;p++)for(int i=0;i<7;i++)celllist[fill[pcell[p][i]]++]=p;free(fill);}
static int sinS[NC],scells[NC],sn,scellidx[NC],s_start[NC+1],*s_list;
static int s_bc[MAXPL],s_cnt[NC]; static char s_cov[NC];
static int s_cur,best,s_stack[MAXPL],s_stackn,beststack[MAXPL];
static long nodes,limit; static int aborted;
static int splstamp[MAXPL],splstampv=0;
static void build_S(){
 sn=0;for(int c=0;c<NC;c++)scellidx[c]=-1;
 for(int c=0;c<NC;c++)if(sinS[c]){scellidx[c]=sn;scells[sn++]=c;}
 splstampv++;
 for(int i=0;i<sn;i++){int c=scells[i];for(int k=cellstart[c];k<cellstart[c+1];k++){int q=celllist[k];if(splstamp[q]==splstampv)continue;splstamp[q]=splstampv;int ok=1;for(int t=0;t<7;t++)if(!sinS[pcell[q][t]]){ok=0;break;}if(ok)for(int t=0;t<7;t++)s_start[scellidx[pcell[q][t]]+1]++;}}
 for(int i=0;i<sn;i++)s_start[i+1]+=s_start[i];
 s_list=malloc(sizeof(int)*s_start[sn]);int*fill=malloc(sizeof(int)*sn);memcpy(fill,s_start,sizeof(int)*sn);
 splstampv++;
 for(int i=0;i<sn;i++){int c=scells[i];for(int k=cellstart[c];k<cellstart[c+1];k++){int q=celllist[k];if(splstamp[q]==splstampv)continue;splstamp[q]=splstampv;int ok=1;for(int t=0;t<7;t++)if(!sinS[pcell[q][t]]){ok=0;break;}if(ok)for(int t=0;t<7;t++)s_list[fill[scellidx[pcell[q][t]]]++]=q;}}
 free(fill);
 for(int i=0;i<sn;i++){s_cnt[i]=s_start[i+1]-s_start[i];s_cov[i]=0;}
 memset(s_bc,0,sizeof(int)*np);s_cur=0;s_stackn=0;
}
static void splace(int q){for(int j=0;j<7;j++)s_cov[scellidx[pcell[q][j]]]=1;
 for(int j=0;j<7;j++){int di=scellidx[pcell[q][j]];for(int k=s_start[di];k<s_start[di+1];k++){int q2=s_list[k];if(s_bc[q2]==0){for(int t=0;t<7;t++)s_cnt[scellidx[pcell[q2][t]]]--;}s_bc[q2]++;}}
 s_stack[s_stackn++]=q;s_cur++;}
static void sunplace(int q){s_stackn--;s_cur--;
 for(int j=0;j<7;j++){int di=scellidx[pcell[q][j]];for(int k=s_start[di];k<s_start[di+1];k++){int q2=s_list[k];s_bc[q2]--;if(s_bc[q2]==0){for(int t=0;t<7;t++)s_cnt[scellidx[pcell[q2][t]]]++;}}}
 for(int j=0;j<7;j++)s_cov[scellidx[pcell[q][j]]]=0;}
static void sdfs(int freecnt){
 if(s_cur>best){best=s_cur;memcpy(beststack,s_stack,sizeof(int)*s_stackn);}
 if(++nodes>limit){aborted=1;return;}
 if(s_cur + freecnt/7 <= best) return;
 int bc=-1,bv=1000000;
 for(int i=0;i<sn;i++)if(!s_cov[i]){int v=s_cnt[i];if(v<bv){bv=v;bc=i;if(v==0)break;}}
 if(bc<0) return;
 if(bv>0){
  for(int k=s_start[bc];k<s_start[bc+1];k++){int q=s_list[k];if(s_bc[q])continue;splace(q);sdfs(freecnt-7);sunplace(q);if(aborted)return;}
 }
 if(s_cur+freecnt/7>best){s_cov[bc]=1;sdfs(freecnt-1);s_cov[bc]=0;}
}
int main(int argc,char**argv){
 int W=argc>1?atoi(argv[1]):7,H=argc>2?atoi(argv[2]):7; long lim=argc>3?atol(argv[3]):5000000;
 if(argc>4)rngstate=atoll(argv[4])*2654435761ULL+7;
 buildshapes();buildplacements();
 for(int c=0;c<NC;c++)sinS[c]=0;
 for(int y=0;y<H;y++)for(int x=0;x<W;x++)sinS[x+y*N]=1;
 build_S();
 // initial greedy solution
 best=0;
 for(int rep=0;rep<50;rep++){
  // greedy random: place until stuck
  for(int i=0;i<sn;i++){s_cnt[i]=s_start[i+1]-s_start[i];s_cov[i]=0;}
  memset(s_bc,0,sizeof(int)*np);s_cur=0;s_stackn=0;
  int freecnt=sn;
  while(1){
    int bc=-1,bv=1000000,cnt=0;
    for(int i=0;i<sn;i++)if(!s_cov[i]){int v=s_cnt[i];if(v>0){if(v<bv){bv=v;bc=i;cnt=1;}else if(v==bv){cnt++;if(rnd(cnt)==0)bc=i;}}}
    if(bc<0)break;
    int ch=-1,nv=0;
    for(int k=s_start[bc];k<s_start[bc+1];k++){int q=s_list[k];if(s_bc[q]==0){nv++;if(rnd(nv)==0)ch=q;}}
    if(ch<0)break;
    splace(ch);freecnt-=7;
  }
  if(s_cur>best){best=s_cur;memcpy(beststack,s_stack,sizeof(int)*s_stackn);}
 }
 printf("region %dx%d cells %d greedy best %d\n",W,H,sn,best);
 for(int i=0;i<sn;i++){s_cnt[i]=s_start[i+1]-s_start[i];s_cov[i]=0;}
 memset(s_bc,0,sizeof(int)*np);s_cur=0;s_stackn=0;
 nodes=0;limit=lim;aborted=0;
 sdfs(sn);
 printf("optimal(bounded) %d  nodes %ld aborted %d  holes %d\n",best,nodes,aborted,sn-7*best);
 return 0;
}
