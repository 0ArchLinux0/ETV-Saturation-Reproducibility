#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
#include <map>
#include <stdexcept>
using namespace std;

struct Triple { int a,b,c; };

struct Enumerator {
    int n, m;
    vector<Triple> tr;
    int idx[10][10][10]{};
    vector<int8_t> val;
    uint64_t total=0, free_count=0, safe_sum=0;
    int safe_min=1000000, safe_max=0;
    map<int,uint64_t> safe_hist;

    explicit Enumerator(int nn): n(nn) {
        for(int i=0;i<n;i++) for(int j=i+1;j<n;j++) for(int k=j+1;k<n;k++) {
            idx[i][j][k]=(int)tr.size(); tr.push_back({i,j,k});
        }
        m=(int)tr.size(); val.assign(m,0);
    }

    int at(int a,int b,int c) const {
        int inv=0;
        if(a>b) inv++;
        if(a>c) inv++;
        if(b>c) inv++;
        if(a>b) swap(a,b);
        if(b>c) swap(b,c);
        if(a>b) swap(a,b);
        return ((inv&1)?-1:1)*(int)val[idx[a][b][c]];
    }
    int sorted(int a,int b,int c) const { return (int)val[idx[a][b][c]]; }

    bool last_quad_ok(int pos) const {
        const auto t=tr[pos];
        int a=t.a,b=t.b,c=t.c;
        for(int i=0;i<a;i++) {
            int s[4]={sorted(i,a,b),sorted(i,a,c),sorted(i,b,c),sorted(a,b,c)};
            int changes=0;
            for(int k=0;k<3;k++) changes += (s[k]!=s[k+1]);
            if(changes>1) return false;
        }
        return true;
    }

    template<class Sign>
    static bool has_chain(int N, int len, int wanted, Sign sign) {
        if(len>N) return false;
        vector<int> pick(len);
        bool found=false;
        auto rec=[&](auto&& self,int depth,int next)->void {
            if(found) return;
            if(depth==len) {
                for(int i=0;i+2<len;i++) if(sign(pick[i],pick[i+1],pick[i+2])!=wanted) return;
                found=true; return;
            }
            for(int x=next;x<=N-(len-depth);x++) { pick[depth]=x; self(self,depth+1,x+1); if(found)return; }
        };
        rec(rec,0,0); return found;
    }

    template<class Sign>
    static bool has_ngon(int N, int size, Sign sign) {
        if(size>N) return false;
        vector<int> subset(size);
        bool found=false;
        auto rec=[&](auto&& self,int depth,int next)->void {
            if(found) return;
            if(depth<size) {
                for(int x=next;x<=N-(size-depth);x++) { subset[depth]=x; self(self,depth+1,x+1); if(found)return; }
                return;
            }
            int internal=size-2;
            for(int mask=0;mask<(1<<internal);mask++) {
                vector<int> cup{subset.front()}, cap{subset.front()};
                for(int r=0;r<internal;r++) {
                    if((mask>>r)&1) cup.push_back(subset[r+1]);
                    else cap.push_back(subset[r+1]);
                }
                cup.push_back(subset.back()); cap.push_back(subset.back());
                bool ok=true;
                for(int i=0;i+2<(int)cup.size();i++) if(sign(cup[i],cup[i+1],cup[i+2])!=1) {ok=false;break;}
                if(!ok) continue;
                for(int i=0;i+2<(int)cap.size();i++) if(sign(cap[i],cap[i+1],cap[i+2])!=-1) {ok=false;break;}
                if(ok) {found=true;return;}
            }
        };
        rec(rec,0,0); return found;
    }

    // Fixed (6,4,6) predicate at every input size; see the raw-mask audit for (5,4,5).
    bool is_646_free() const {
        auto sign=[&](int a,int b,int c){return at(a,b,c);};
        return !has_chain(n,4,-1,sign) && !has_chain(n,6,1,sign) && !has_ngon(n,6,sign);
    }

    vector<int> ray_order(int p) const {
        vector<int> rays;
        for(int i=0;i<n;i++) if(i!=p) rays.push_back(i);
        auto slope_less=[&](int i,int j) {
            int d=at(p,i,j);
            int dx=((i>p)?1:-1)*((j>p)?1:-1);
            // slope_j - slope_i has sign d/dx.
            return d==dx;
        };
        stable_sort(rays.begin(),rays.end(),slope_less);
        return rays;
    }

    int old_index(int newi,int pos) const { return newi<pos?newi:newi-1; }

    bool ext_free(int p,int side,int cut,const vector<int>& rays) const {
        const int N=n+1, pos=(side<0?p:p+1), oldp=(p<pos?p:p+1), q=pos;
        int rank[10]; for(int r=0;r<(int)rays.size();r++) rank[rays[r]]=r;
        vector<int8_t> ev((size_t)N*(N-1)*(N-2)/6,0);
        int eidx[10][10][10]{}; int z=0;
        for(int i=0;i<N;i++) for(int j=i+1;j<N;j++) for(int k=j+1;k<N;k++) eidx[i][j][k]=z++;
        auto eset=[&](int a,int b,int c)->int8_t& {
            if(a>b)swap(a,b); if(b>c)swap(b,c); if(a>b)swap(a,b);
            return ev[eidx[a][b][c]];
        };
        auto eget=[&](int a,int b,int c)->int {
            int inv=0; if(a>b)inv++;if(a>c)inv++;if(b>c)inv++;
            if(a>b)swap(a,b);if(b>c)swap(b,c);if(a>b)swap(a,b);
            return ((inv&1)?-1:1)*(int)ev[eidx[a][b][c]];
        };
        for(int a=0;a<N;a++) for(int b=a+1;b<N;b++) for(int c=b+1;c<N;c++) {
            int v;
            bool hasq=(a==q||b==q||c==q);
            if(!hasq) {
                v=sorted(old_index(a,pos),old_index(b,pos),old_index(c,pos));
            } else {
                int others[2],cnt=0;
                if(a!=q)others[cnt++]=a; if(b!=q)others[cnt++]=b; if(c!=q)others[cnt++]=c;
                if(others[0]!=oldp && others[1]!=oldp) {
                    int oi[3];
                    for(int r=0;r<3;r++) {
                        int u=(r==0?a:(r==1?b:c));
                        oi[r]=(u==q?p:old_index(u,pos));
                    }
                    v=at(oi[0],oi[1],oi[2]);
                } else {
                    int unew=(others[0]==oldp?others[1]:others[0]);
                    int oi=old_index(unew,pos);
                    int dx=(oi>p)?1:-1;
                    int ray_sign=(rank[oi]>=cut)?1:-1; // slope(p,oi)-s
                    v=dx*ray_sign;
                }
            }
            eset(a,b,c)=(int8_t)v;
        }
        auto sign=[&](int a,int b,int c){return eget(a,b,c);};
        for(int a=0;a<N;a++) for(int b=a+1;b<N;b++)
            for(int c=b+1;c<N;c++) for(int d=c+1;d<N;d++) {
                int seq[4]={sign(a,b,c),sign(a,b,d),sign(a,c,d),sign(b,c,d)};
                int changes=0;
                for(int t=0;t<3;t++) changes+=(seq[t]!=seq[t+1]);
                if(changes>1) return false;
            }
        // The extension check uses the same fixed (6,4,6) target.
        return !has_chain(N,4,-1,sign) && !has_chain(N,6,1,sign) && !has_ngon(N,6,sign);
    }

    void count_local() {
        int safe=0;
        for(int p=0;p<n;p++) {
            auto rays=ray_order(p);
            for(int side: {-1,1}) for(int cut=0;cut<n;cut++)
                safe += ext_free(p,side,cut,rays);
        }
        safe_sum+=safe; safe_min=min(safe_min,safe); safe_max=max(safe_max,safe); safe_hist[safe]++;
    }

    void dfs(int pos) {
        if(pos==m) {
            total++;
            if(is_646_free()) { free_count++; count_local(); }
            return;
        }
        val[pos]=-1;
        if(last_quad_ok(pos)) dfs(pos+1);
        val[pos]=1;
        if(last_quad_ok(pos)) dfs(pos+1);
        val[pos]=0;
    }

    void run() { dfs(0); }
    void print() const {
        cout << "n=" << n << " signotopes=" << total << " free_646=" << free_count;
        cout << " safe_total=" << safe_sum << " safe_min=" << (free_count?safe_min:0)
             << " safe_max=" << safe_max << " histogram=";
        bool first=true; for(auto [k,v]:safe_hist) { if(!first)cout<<","; first=false;cout<<k<<":"<<v; }
        cout << "\n";
    }
};

int main(int argc,char**argv) {
    vector<int> ns;
    if(argc>1) for(int i=1;i<argc;i++) ns.push_back(stoi(argv[i])); else ns={7,8};
    for(int n:ns) { Enumerator e(n);e.run();e.print(); }
    return 0;
}
