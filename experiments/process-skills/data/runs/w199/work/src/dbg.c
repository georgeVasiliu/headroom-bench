#define main oldmain
#include "dlx.c"
#undef main
int main(){
  rs=12345;
  int cur[7][2]; memcpy(cur,base,sizeof cur);
  for(int r=0;r<4;r++){
    int nxt[7][2];
    for(int i=0;i<7;i++){nxt[i][0]=cur[i][1];nxt[i][1]=-cur[i][0];}
    memcpy(cur,nxt,sizeof cur);
    addshape(cur);
    int mir[7][2];
    for(int i=0;i<7;i++){mir[i][0]=-cur[i][0];mir[i][1]=cur[i][1];}
    addshape(mir);
  }
  int nr=0;
  for(int s=0;s<nsh;s++){
    int w=0,h=0;
    for(int i=0;i<7;i++){if(shapes[s][i][0]+1>w)w=shapes[s][i][0]+1;if(shapes[s][i][1]+1>h)h=shapes[s][i][1]+1;}
    for(int ox=0;ox+w<=N;ox++)for(int oy=0;oy+h<=N;oy++){
      for(int i=0;i<7;i++) rowsbuf[nr][i]=(oy+shapes[s][i][1])*N+ox+shapes[s][i][0];
      nr++;
    }
  }
  fprintf(stderr,"nsh=%d nr=%d\n",nsh,nr);
  initdlx(NC,nr,rowsbuf);
  fprintf(stderr,"init ok nn=%d\n",nn);
  int steps=0;
  while(R[0]!=0){
    int best=-1,bests=1<<28;
    for(int c=R[0];c!=0;c=R[c]){ if(S[c]<bests){bests=S[c];best=c; if(bests==0)break;} }
    steps++;
    if(steps<5||steps%200==0) fprintf(stderr,"step %d best %d size %d hdr %d\n",steps,best,bests,R[0]);
    if(steps>3000){fprintf(stderr,"too many steps\n");break;}
    if(bests==0){ cover(best); continue; }
    int cnt=0; static int cand[4000];
    for(int i=D[best];i!=best;i=D[i]) cand[cnt++]=i;
    int pick=cand[rnd(cnt)];
    cover(C[pick]);
    for(int j=R[pick];j!=pick;j=R[j]) cover(C[j]);
  }
  fprintf(stderr,"steps=%d\n",steps);
  return 0;
}
