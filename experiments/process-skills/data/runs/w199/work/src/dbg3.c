#define main oldmain
#include "dlx.c"
#undef main
int main(){ setvbuf(stdout,NULL,_IONBF,0);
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
      for(int i=0;i<7;i++) rowsbuf[nr][i]=(oy+shapes[s][i][1])*N+ox+shapes[s][i][0]+1;
      nr++;
    }
  }
  initdlx(NC,nr,rowsbuf);
  printf("nn=%d R0=%d L0=%d S[1]=%d S[1105]=%d\n",nn,R[0],L[0],S[1],S[1105]);
  int steps=0,holes=0;
  while(R[0]!=0){
    int best=-1,bests=1<<28;
    for(int c=R[0];c!=0;c=R[c]){ if(S[c]<bests){bests=S[c];best=c; if(bests==0)break;} }
    steps++;
    if(bests==0){ cover(best); holes++; continue; }
    int cnt=0; static int cand[4000];
    for(int i=D[best];i!=best;i=D[i]) cand[cnt++]=i;
    int pick=cand[rnd(cnt)];
    cover(C[pick]);
    for(int j=R[pick];j!=pick;j=R[j]) cover(C[j]);
    if(steps%50==0) printf("steps %d holes %d hdr %d\n",steps,holes,R[0]);
    if(steps>5000){printf("RUNAWAY\n");break;}
  }
  printf("steps=%d holes=%d pieces=%d\n",steps,holes,(NC-holes)/7);
  return 0;
}
