// Local search for nested K / 48 layout. Upper bounds only.
// cl /O2 /std:c++17 /EHsc solve.cpp
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <string>
#include <random>
#include <vector>
#include <array>
using namespace std;
constexpr int N=172,R=48,Z=16;
struct Input {
 int w[N][N];vector<int> d[4][N],nb[N];int startx[16][N],starty[16][R];
 Input(){
  ifstream f("model.txt");
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){
   f>>w[i][j];if(w[i][j])nb[i].push_back(j);
  }
  for(int b=1;b<=3;b++)for(int i=0;i<N;i++){
   int l;f>>l;while(l--){int a;f>>a;d[b][i].push_back(a);}
  }
  for(int k=12;k<=15;k++){for(int& x:startx[k])f>>x;for(int& y:starty[k])f>>y;}
  if(!f)throw runtime_error("model");
 }
};
Input I; int (&w)[N][N]=I.w; string tag;
uint64_t seed=53274654;
inline unsigned rnd(){seed^=seed<<13;seed^=seed>>7;seed^=seed<<17;return (unsigned)(seed>>20);}
inline int rnd(int n){return (int)(((uint64_t)rnd()*n)>>32);}
inline double u(){return (rnd()+.5)*2.3283064365386963e-10;}
template<class T>int pick(T&v){return v[rnd((int)v.size())];}
int targets[Z]={0,0,100662,28805,12997,7328,4501,2867,1889,1359,992,714,469,374,302,242};
struct Config {int x[N],y[R];};
void save(int k,int b,int value,Config&c,string name){
 ofstream f(name);
 f<<k<<" "<<b<<" "<<value<<"\n";
 for(int a:c.x)f<<a<<" ";f<<"\n";for(int a:c.y)f<<a<<" ";f<<"\n";
}
struct Search:Config{
 int k,b,score,bad;vector<int>*d;
 int H[N][Z],C[N][R],A[R][Z],E[R][R],cnt[Z];
 int movable[N],ml=0; bool valid[N][R];
 int best=100662,localbest,record;Config sol,trial;
 double cost(double p){return score+bad*p;}
 void init(int K,int B,Config&v){
  k=K;b=B;d=I.d[b];ml=0;
  memset(H,0,sizeof(H));memset(C,0,sizeof(C));memset(A,0,sizeof(A));memset(E,0,sizeof(E));memset(cnt,0,sizeof(cnt));
  memset(valid,0,sizeof(valid));score=bad=0;
  for(int i=0;i<R;i++)cnt[y[i]=v.y[i]]++;
  for(int i=0;i<N;i++){
   for(int a:d[i])valid[i][a]=true;
   if(d[i].size()>1)movable[ml++]=i;
   x[i]=valid[i][v.x[i]]?v.x[i]:pick(d[i]);
  }
  for(int i=0;i<N;i++)for(int j:I.nb[i]){
   int e=w[i][j],a=x[i],v=x[j],h=y[v];C[i][v]+=e;H[i][h]+=e;
   A[a][h]+=e;E[a][v]+=e;
   if(i<j){bad+=e*(a==v);score+=e*(y[a]==h);}
  }
 }
 inline void move(int i,int a){
  int z=x[i],g=y[z],h=y[a]; if(z==a)return;
  bad+=C[i][a]-C[i][z];score+=H[i][h]-H[i][g];x[i]=a;
  for(int q=0;q<k;q++){A[z][q]-=H[i][q];A[a][q]+=H[i][q];}
  for(int j:I.nb[i]){
   int e=w[i][j],v=x[j];C[j][a]+=e;C[j][z]-=e;
   H[j][h]+=e;H[j][g]-=e;
   E[a][v]+=e;E[v][a]+=e;E[z][v]-=e;E[v][z]-=e;
   A[v][h]+=e;A[v][g]-=e;
  }
 }
 inline int delta(int i,int h){return h==y[i]?0:A[i][h]-A[i][y[i]]+E[i][i];}
 inline void merge(int i,int h){
  int g=y[i];if(h==g)return;
  score+=delta(i,h);y[i]=h;cnt[g]--;cnt[h]++;
  for(int j=0;j<R;j++){A[j][g]-=E[i][j];A[j][h]+=E[i][j];}
  for(int j=0;j<N;j++){H[j][g]-=C[j][i];H[j][h]+=C[j][i];}
 }
 void watch(){
  if(bad||score>=localbest)return;
  localbest=score;trial=*this;
  if(localbest<best){best=localbest;sol=trial;}
  if(score<targets[k]){
   targets[k]=score;
   cout<<"IMPROVED "<<tag<<" "<<k<<" "<<b<<" "<<score<<endl;
   save(k,b,score,*this,tag+"_"+to_string(k)+"_best.txt");
  }
 }
 int idx[N*8],old[N*8],len;
 inline void act(int i,int a){if(x[i]!=a){idx[len]=i;old[len++]=x[i];move(i,a);}}
 inline void undo(){while(len){--len;move(idx[len],old[len]);}}
 inline bool accept(double diff,double T){return diff<=0||(diff<22*T&&u()<exp(-diff/T));}
 int bestx(int i,double p,int skip=-1){
  int a=x[i],j=-1,n=0;double v=1e12;
  for(int h:d[i])if(h!=skip){
   double cost=H[i][y[h]]+p*C[i][h];
   if(cost<v){j=h;v=cost;n=1;}else if(cost==v&&!rnd(++n))j=h;
  }
  return j==-1?a:j;
 }
 void descend(double p,int iter,int g=-1,int h=-1){
  for(int t=0;t<iter;t++){
   int num=len,j=rnd(ml);
   for(int q=0;q<ml;q++){
    if(++j==ml)j=0;
    int i=movable[j],z=x[i],q0=y[z];
    if(t==0&&g>=0&&q0!=g&&q0!=h&&!C[i][z]&&H[i][q0]==0)continue;
    if(!C[i][z]&&!H[i][q0]&&rnd(8))continue;
    int a=bestx(i,p);
    if(a==z)continue;
    if(H[i][q0]-H[i][y[a]]+p*(C[i][z]-C[i][a])<=1e-9&&rnd(8))continue;
    act(i,a);
   }
   if(len==num)break;
  }
 }
 void step(double T,double p){
  int q=rnd(1000);double base=cost(p);len=0;
  if(q<450){
   int i=movable[rnd(ml)],a=x[i];
   if(q<215)for(int t=0;t<12&&H[i][y[a]]==0&&!C[i][a];t++){i=movable[rnd(ml)];a=x[i];}
   int h=(q%3)?pick(d[i]):bestx(i,p,a);if(h==a)return;
   int diff=H[i][y[h]]-H[i][y[a]],db=C[i][h]-C[i][a];
   if(q>=60){
    if(diff==0&&db==0&&rnd(8))return;
    if(accept(diff+p*db,T))move(i,h);
   }else{
    if(diff+p*db>1000)return;
    act(i,h);
    int j=h;
    for(int t=0;t<8;t++){
     int v=-1,n=0;
     for(int v0:I.nb[i])if(x[v0]==j&&d[v0].size()>1&&!rnd(++n))v=v0;
     if(v<0)break;
     int dst=bestx(v,p,j);act(v,dst);j=dst;i=v;
    }
    if(!rnd(4))descend(p,2);
    if(!accept(cost(p)-base,T))undo();
   }
  }else{
   int i=rnd(R),g=y[i],j=rnd(100)<58?rnd(R):-1,h=j<0?rnd(k):y[j];
   if(g==h||(j<0&&cnt[g]==1))return;
   int gain=delta(i,h)+(j<0?0:delta(j,g)-2*E[i][j]);
   if(q<907){
    if(!gain&&rnd(3))return;
    if(!accept(gain,T))return;
    merge(i,h);if(j>=0)merge(j,g);return;
   }
   if(gain>max(2000/k,int(25*T))&&rnd(25))return;
   merge(i,h);if(j>=0)merge(j,g);
   int a=-1,c=-1,ga=0,gc=0;
   if(q>=970){
    a=rnd(R);c=rnd(R);ga=y[a];gc=y[c];merge(a,gc);merge(c,ga);
   }
   // Remove costly newly displaced classes together. Repair in random order.
   if(q%4==0){
    int order=rnd(ml);
    for(int t=0;t<ml;t++){
     if(++order==ml)order=0;int v=movable[order];
     if((y[x[v]]==g||y[x[v]]==h)&&(H[v][y[x[v]]]>0||C[v][x[v]]>0)&&rnd(4)==0)
      act(v,pick(d[v]));
    }
   }
   descend(p,1+rnd(3),g,h);
   if(!accept(cost(p)-base,T)){
    undo();if(a>=0){merge(c,gc);merge(a,ga);}
    if(j>=0)merge(j,h);merge(i,g);
   }
  }
 }
 void run(int K,int B,int iterations,Config&start,int phase){
  init(K,B,start);localbest=1000000;
  double factor=k>=12?1.:min(20.,pow(12./k,2.1));
  double T=factor*(.6+u()*5.3),end=.079*factor;
  double p=phase%3==0?10:phase%3==1?.12:1.07;
  double tc=exp(log(end/T)/iterations),pc=exp(log(26*factor/p)/iterations);
  watch();for(int j=0;j<iterations;j++){T*=tc;p*=pc;step(T,p);watch();}
  len=0;descend(1e4,6);watch();
 }
};
Search S;
#ifndef SKIP_MAIN
int main(int argc,char**argv){
 if(argc<7){cout<<"solve tag kmin kmax seed starts proposals [branch]";return 1;}
 tag=argv[1];int l=atoi(argv[2]),r=atoi(argv[3]);seed=atoll(argv[4]);int trials=atoi(argv[5]),iters=atoi(argv[6]);
 if(l<2||r>14||l>r||iters<=0||trials<=0||seed==0||(argc>7&&(atoi(argv[7])<1||atoi(argv[7])>3)))return 2;
 Config bank[16][6];int score[16][6];for(int k=l;k<=r;k++){
  for(int a=0;a<6;a++){
   int q=max(12,k);
   copy(I.startx[q],I.startx[q]+N,bank[k][a].x);copy(I.starty[q],I.starty[q]+R,bank[k][a].y);
   for(int&h:bank[k][a].y)h%=k;
   score[k][a]=1000000;
  }
 }
 auto begin=chrono::steady_clock::now();
 auto ms=[&](){return chrono::duration<double>(chrono::steady_clock::now()-begin).count();};
 for(int t=0;t<trials;t++){
  int k=l+(t%(r-l+1)),a=rnd(6),b=argc>7?atoi(argv[7]):1+rnd(3);Config v=bank[k][a];
  if(t%9==0||score[k][a]==1000000)v=bank[k][0];
  if(k<r&&rnd(6)==0){v=bank[k+1][0];int h=rnd(k);for(int&g:v.y)if(g==k)g=h;}
  if(k>l&&rnd(7)==0){
   v=bank[k-1][0];int cnt[Z]={};for(int g:v.y)cnt[g]++;
   for(;;){int j=rnd(R);if(cnt[v.y[j]]>1){v.y[j]=k-1;break;}}
  }
  if(t%5==1)for(int j=0;j<rnd(16)+1;j++)swap(v.y[rnd(R)],v.y[rnd(R)]);
  S.run(k,b,iters,v,t);
  if(S.localbest<1000000){
   int d=0;for(int j=1;j<6;j++)if(score[k][j]>score[k][d])d=j;
   if(S.localbest<score[k][0]){bank[k][d]=bank[k][0];score[k][d]=score[k][0];d=0;}
   else if(S.localbest>score[k][d]&&rnd(10))d=-1;
   if(d>0||d==0&&S.localbest<=score[k][0]){bank[k][d]=S.trial;score[k][d]=S.localbest;}
  }
  if(t%30==0){cout<<"progress "<<ms()<<" "<<t;for(int j=l;j<=r;j++)cout<<" "<<j<<":"<<score[j][0];cout<<endl;}
 }
}
#endif
