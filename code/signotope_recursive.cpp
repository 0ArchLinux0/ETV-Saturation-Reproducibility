#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <utility>
#include <vector>
using namespace std;

struct Stats {
    uint64_t total=0, free=0, safe_total=0;
    int safe_min=1000000, safe_max=0;
    map<int,uint64_t> histogram;
};

struct RecursiveSignotopes {
    int max_n;
    int8_t chi[10][10][10]{};
    Stats stats[10];

    explicit RecursiveSignotopes(int limit): max_n(limit) {}

    int orientation(int a,int b,int c) const {
        int inv=(a>b)+(a>c)+(b>c);
        if(a>b) swap(a,b);
        if(b>c) swap(b,c);
        if(a>b) swap(a,b);
        return (inv&1 ? -1:1)*(int)chi[a][b][c];
    }

    static int parity3(int a,int b,int c) {
        return ((a>b)+(a>c)+(b>c))&1 ? -1:1;
    }

    template<class Sign>
    bool has_chain(int n,int len,int wanted,Sign sign) const {
        if(len>n) return false;
        for(int mask=0;mask<(1<<n);mask++) {
            if(__builtin_popcount((unsigned)mask)!=len) continue;
            int v[10],k=0;
            for(int i=0;i<n;i++) if(mask>>i&1) v[k++]=i;
            bool ok=true;
            for(int i=0;i+2<len;i++) if(sign(v[i],v[i+1],v[i+2])!=wanted) {ok=false;break;}
            if(ok) return true;
        }
        return false;
    }

    template<class Sign>
    bool has_hexagon(int n,Sign sign) const {
        if(n<6) return false;
        for(int mask=0;mask<(1<<n);mask++) {
            if(__builtin_popcount((unsigned)mask)!=6) continue;
            int v[6],k=0;
            for(int i=0;i<n;i++) if(mask>>i&1) v[k++]=i;
            for(int split=0;split<16;split++) {
                int cup[6],cap[6],nc=0,na=0;
                cup[nc++]=v[0]; cap[na++]=v[0];
                for(int r=0;r<4;r++) {
                    if(split>>r&1) cup[nc++]=v[r+1];
                    else cap[na++]=v[r+1];
                }
                cup[nc++]=v[5]; cap[na++]=v[5];
                bool ok=true;
                for(int i=0;i+2<nc;i++) if(sign(cup[i],cup[i+1],cup[i+2])!=1) {ok=false;break;}
                if(!ok) continue;
                for(int i=0;i+2<na;i++) if(sign(cap[i],cap[i+1],cap[i+2])!=-1) {ok=false;break;}
                if(ok) return true;
            }
        }
        return false;
    }

    template<class Sign>
    bool is_646_free(int n,Sign sign) const {
        // Fixed (6,4,6) predicate at every input size.
        return !has_chain(n,4,-1,sign) && !has_chain(n,6,1,sign) && !has_hexagon(n,sign);
    }
    template<class Sign>
    bool is_signotope(int n,Sign sign) const {
        for(int a=0;a<n;a++) for(int b=a+1;b<n;b++)
            for(int c=b+1;c<n;c++) for(int d=c+1;d<n;d++) {
                int q[4]={sign(a,b,c),sign(a,b,d),sign(a,c,d),sign(b,c,d)};
                int changes=0;
                for(int i=0;i<3;i++) changes+=(q[i]!=q[i+1]);
                if(changes>1) return false;
            }
        return true;
    }

    int old_to_ext(int i,int qpos) const { return i<qpos ? i : i+1; }
    int ext_to_old(int i,int qpos) const { return i<qpos ? i : i-1; }

    vector<int> ray_order(int n,int p) const {
        vector<int> rays;
        for(int i=0;i<n;i++) if(i!=p) rays.push_back(i);
        auto less_slope=[&](int i,int j) {
            int d=orientation(p,i,j);
            int dx=((i>p)?1:-1)*((j>p)?1:-1);
            return d==dx;
        };
        sort(rays.begin(),rays.end(),less_slope);
        return rays;
    }

    int local_safe_count(int n) const {
        int safe=0;
        for(int p=0;p<n;p++) {
            vector<int> rays=ray_order(n,p);
            int rank[10];
            for(int i=0;i<(int)rays.size();i++) rank[rays[i]]=i;
            for(int side: {-1,1}) for(int cut=0;cut<n;cut++) {
                const int N=n+1, qpos=(side<0?p:p+1), ppos=old_to_ext(p,qpos);
                int8_t ext[10][10][10]{};
                auto setext=[&](int a,int b,int c,int val) {
                    if(a>b) swap(a,b); if(b>c) swap(b,c); if(a>b) swap(a,b);
                    ext[a][b][c]=(int8_t)val;
                };
                for(int a=0;a<N;a++) for(int b=a+1;b<N;b++) for(int c=b+1;c<N;c++) {
                    int qcount=(a==qpos)+(b==qpos)+(c==qpos);
                    int val;
                    if(!qcount) {
                        val=orientation(ext_to_old(a,qpos),ext_to_old(b,qpos),ext_to_old(c,qpos));
                    } else {
                        int extv[3]={a,b,c};
                        int oldv[3];
                        for(int t=0;t<3;t++) oldv[t]=(extv[t]==qpos ? p : (extv[t]<qpos ? extv[t] : extv[t]-1));
                        bool has_p=false;
                        int r=-1;
                        for(int t=0;t<3;t++) if(extv[t]!=qpos) {
                            if(oldv[t]==p) has_p=true;
                            else r=oldv[t];
                        }
                        if(!has_p) {
                            val=orientation(oldv[0],oldv[1],oldv[2]);
                        } else {
                            int slope_diff=(rank[r]>=cut)?1:-1;
                            int dx=(r>p)?1:-1;
                            int qpr=-side*dx*slope_diff;
                            val=parity3(qpos,ppos,old_to_ext(r,qpos))*qpr;
                        }
                    }
                    setext(a,b,c,val);
                }
                auto extsign=[&](int a,int b,int c) {
                    int inv=(a>b)+(a>c)+(b>c);
                    if(a>b) swap(a,b); if(b>c) swap(b,c); if(a>b) swap(a,b);
                    return (inv&1?-1:1)*(int)ext[a][b][c];
                };
                if(is_signotope(N,extsign) && is_646_free(N,extsign)) safe++;
            }
        }
        return safe;
    }

    void enumerate_extension(int n,const vector<pair<int,int>>& pairs,int pos) {
        if(pos==(int)pairs.size()) {
            process(n+1);
            return;
        }
        auto [j,k]=pairs[pos];
        for(int s: {-1,1}) {
            chi[j][k][n]=(int8_t)s;
            bool ok=true;
            for(int i=0;i<j;i++) {
                int seq[4]={orientation(i,j,k),orientation(i,j,n),orientation(i,k,n),orientation(j,k,n)};
                int changes=0;
                for(int t=0;t<3;t++) changes+=(seq[t]!=seq[t+1]);
                if(changes>1) {ok=false;break;}
            }
            if(ok) enumerate_extension(n,pairs,pos+1);
            chi[j][k][n]=0;
        }
    }

    void process(int n) {
        Stats& st=stats[n]; st.total++;
        auto sign=[&](int a,int b,int c){return orientation(a,b,c);};
        if(is_646_free(n,sign)) {
            st.free++;
            int safe=local_safe_count(n);
            st.safe_total+=safe;
            st.safe_min=min(st.safe_min,safe);
            st.safe_max=max(st.safe_max,safe);
            st.histogram[safe]++;
        }
        if(n==max_n) return;
        vector<pair<int,int>> pairs;
        for(int i=0;i<n;i++) for(int j=i+1;j<n;j++) pairs.push_back({i,j});
        enumerate_extension(n,pairs,0);
    }

    void run() {
        for(int s: {-1,1}) { chi[0][1][2]=(int8_t)s; process(3); chi[0][1][2]=0; }
    }

    void print() const {
        for(int n=3;n<=max_n;n++) {
            const Stats& st=stats[n];
            cout<<"n="<<n<<" signotopes="<<st.total<<" free_646="<<st.free;
            cout<<" safe_total="<<st.safe_total<<" safe_min="<<(st.free?st.safe_min:0)<<" safe_max="<<st.safe_max<<" histogram=";
            bool first=true;
            for(auto [k,v]:st.histogram) { if(!first) cout<<","; first=false; cout<<k<<":"<<v; }
            cout<<"\n";
        }
    }
};

int main(int argc,char**argv) {
    int n=(argc>1)?stoi(argv[1]):8;
    RecursiveSignotopes e(n); e.run(); e.print(); return 0;
}
