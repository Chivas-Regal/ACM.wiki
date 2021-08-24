<h1 align="center">This is Chivas_Regal's 《Algorithm Template》</h1>

- [Part 5 字符串](#part-5-字符串)
  - [Part 5.2 KMP](#part-52-kmp)
- [Part 6 数学](#part-6-数学)
  - [Part 6.7 线性代数](#part-67-线性代数)
    - [Part 6.7.1 矩阵ksm加速](#part-671-矩阵ksm加速)
    - [Part 6.7.2 高斯消元](#part-672-高斯消元)
    - [Part 6.7.3 线性基](#part-673-线性基)
  - [Part 6.8 多项式](#part-68-多项式)
    - [Part 6.8.1 FFT多项式乘法](#part-681-fft多项式乘法)
- [Part 7 数据结构](#part-7-数据结构)
  - [Part 7.6 ST表](#part-76-st表)
  - [Part 7.7 点分治](#part-77-点分治)
- [Part 8 图论](#part-8-图论)
  - [Part 8.1 最短路问题](#part-81-最短路问题)
    - [Part 8.1.1 DIJKSTRA](#part-811-dijkstra)

# Part 5 字符串

## Part 5.2 KMP

```cpp
const int N = 1e5 + 10;

class KMP_node{
private:
        int n, m;
        string a, b;
        int nxt[N];

public:
        inline KMP_node () {
                n = inputInt();
                m = inputInt();
                cin >> a >> b;
        }
        inline void Get_Next ( ) {
                for ( int i = 0; i < N; i ++ ) nxt[i] = -1;
                int j = -1;
                for ( int i = 0; i + 1 < m; i ++ ) {
                        while ( j >= 0 && b[i + 1] != b[j + 1] ) j = nxt[j];
                        if ( b[i + 1] == b[j + 1] ) j ++;
                        nxt[i + 1] = j;
                }
        }
        inline int KMP ( ) {
                int j = -1;
                for ( int i = -1; i + 1 < n; i ++ ) {
                        while ( j >= 0 && a[i + 1] != b[j + 1] ) j = nxt[j];
                        if ( a[i + 1] == b[j + 1]) j ++;
                        if ( j == m - 1 ) {
                                return i - j + 2;
                        }
                }
                return -1;
        }
};
```
---

# Part 6 数学

## Part 6.7 线性代数

### Part 6.7.1 矩阵ksm加速

```cpp
const int N = /*...*/;
const int mod = /*...*/;
struct Mat{
        ll m[N][N];//j矩阵
        Mat(int flag = 0){//初始化构造函数
                for(int i = 0; i < N; i ++)
                        for(int j = 0; j < N; j ++)
                                m[i][j] = flag * (i == j);
        }
        inline Mat Mul(Mat a, Mat b){//矩阵乘法
                Mat res(0);
                for(int i = 0; i < N; i ++)
                        for(int j = 0; j < N; j ++)
                                for(int k = 0; k < N; k ++)
                                        res.m[i][j] = (res.m[i][j] + a.m[i][k] * b.m[k][j] % mod) % mod;
                return res;
        }
        inline Mat ksm(Mat a, ll b){//矩阵的ksm实现
                Mat res(1);
                while(b){
                        if(b & 1) res = Mul(res, a);
                        a = Mul(a, a);
                        b >>= 1;
                }
                return res;
        }
};
```


### Part 6.7.2 高斯消元

```cpp
const int N = 110;
const double eps = 1e-6; // 有较多比较，使用eps
int n; // 组内一共n个方程
double a[N][N]; // 系数抽出来后的矩阵

inline int Gauss () { // 返回值：0唯一解，1无穷多解，2无解
        int c, r;
        for ( c = 0, r = 0; c < n; c ++ ) { // 一列一列向后枚举
                int t = r; // 维护当前列元素最大的是第几行
                for ( int i = r; i < n; i ++ ) 
                        if ( fabs(a[i][c]) > fabs(a[t][c]) ) t = i; // 维护
                if ( fabs(a[t][c]) < eps ) continue; // 如果最大的都是0的话，那么就跳过这一列
                for ( int i = c; i <= n; i ++ ) swap(a[t][i], a[r][i]); // 把第t行换到上面
                for ( int i = n; i >= c; i -- ) a[r][i] /= a[r][c]; // 把上面这一行的第一个数约成1
                for ( int i = r + 1; i < n; i ++ ) // 下面所有行的当前列消成0
                        if ( fabs(a[i][c]) > eps ) // 如果是0就不消了
                                for ( int j = n; j >= c; j -- ) a[i][j] -= a[r][j] * a[i][c]; // 这个方程的系数都要减
                r ++;
        }
        if ( r < n ) {
                for ( int i = r; i < n; i ++ ) 
                        if ( fabs(a[i][n]) > eps ) return 2; // 无解
                return 1; // 有无穷多组解
        } 

        for ( int i = n - 1; i >= 0; i -- ) 
                for ( int j = i + 1; j < n; j ++ ) 
                        a[i][n] -= a[i][j] * a[j][n]; // 只保留第一个1，后面的都消为0

        return 0; // 有唯一解
}

```

### Part 6.7.3 线性基

```cpp

const int N = 1e4 + 5;
const int MaxBit = 60;

ll a[N];
ll d[MaxBit]; // 初始插入线性基
ll l[MaxBit]; // 新简化的线性基
ll cnt;

inline void Init () { // 线性基的初始化
        cnt = 0; 
        memset(d, 0, sizeof d); 
        memset(l, 0, sizeof l); 
}

inline void Insert ( ll x ) { // 将数据x放入集合建立线性基
        for ( ll i = MaxBit; i >= 0; i -- ) {
                if ( (x >> i) & 1 ) {
                        if ( d[i] ) x ^= d[i];
                        else { d[i] = x; break; }
                }
        }
}
```

## Part 6.8 多项式 

### Part 6.8.1 FFT多项式乘法

```cpp
const int N = 3000010;
const double PI = acos(-1.0);

int n, m;
struct Complex{ // 复数定义结构体
        double x, y;
        inline Complex () {} inline Complex ( double _x, double _y ) : x(_x), y(_y) {}
        Complex operator + ( const Complex& t ) const { return Complex(x + t.x, y + t.y); }
        Complex operator - ( const Complex& t ) const { return Complex(x - t.x, y - t.y); }
        Complex operator * ( const Complex& t ) const { return Complex(x * t.x - y * t.y, x * t.y + y * t.x); }
} a[N], b[N];
int rev[N]; // 分治时候的二进制表示对应的结果二进制表示，即反过来了
int bit, tot; // 位数，总个数

inline void fft ( Complex a[], int inv ) {
        for ( int i = 0; i < tot; i ++ ) if ( i < rev[i] ) swap ( a[i], a[rev[i]] ); // 变成正确的分治结果位置
        for ( int mid = 1; mid < tot; mid <<= 1 ) {
                Complex w1 = Complex(cos(PI / mid), inv * sin(PI / mid)); // 表示 w(down: n, up: 1)
                for ( int i = 0; i < tot; i += mid * 2 ) {
                        Complex wk = Complex(1, 0);
                        for ( int j = 0; j < mid; j ++, wk = wk * w1 ) {
                                Complex x = a[i + j], y =  wk * a[i + j + mid];
                                a[i + j] = x + y, a[i + j + mid] = x - y;
                        }
                }
        }
}

int main () {
        cin >> n >> m;
        // 都放到实部里面
        for ( int i = 0; i <= n; i ++ ) cin >> a[i].x; 
        for ( int i = 0; i <= m; i ++ ) cin >> b[i].x;
        while ( (1 << bit) < n + m + 1 ) bit ++;
        tot = 1 << bit;
        for ( int i = 0; i < tot; i ++ ) rev[i] = (rev[i >> 1] >> 1) | ((i & 1) << (bit - 1));
        fft ( a, 1 ); fft ( b, 1 ); // 系数表示 -> 点表示
        for  ( int i = 0; i  < tot; i ++ ) a[i] = a[i] * b[i];
        fft ( a, -1 );              // 点表示 -> 系数表示
        for ( int i = 0; i <= n + m; i ++ ) cout << (int)(a[i].x / tot + 0.5) << " ";
        return 0;
}
```

# Part 7 数据结构

---
## Part 7.6 ST表
  
成员：$st[i][j]$ 表示以 $i$ 为起点，长度为 $2^i$ 的区间

```cpp
const int N;
int n;
int a[N], st[N][25];
```
  
<span style="display:block; border: 1px solid black; background: yellow;"><b>例：求区间MAX</b></span>

**建表**  

```cpp
inline void BuildST () {
        int k = 32 - __builtin_clz(n) - 1;
        for ( int j = 1; j <= k; j ++ ) {
                ( int i = 1; i + (1 << j) - 1 <= n; i ++ ) {
                        st[i][j] = MAX( st[i][j - 1], st[i + (1 << (j - 1))][j - 1] );
                }
        }
}
```
  
**查询**

```cpp
inline int Query ( int l, int r ) {
        int k = 32 - __builtin_clz(r - l + 1) - 1;
        return MAX ( st[l][k], st[r - (1 << k) + 1][k] );
}
```
---

## Part 7.7 点分治

**成员**
```cpp
const int N = 1e5 + 10;
const int K = 1e8 + 10;

struct Edge {
        int nxt, to, val;
        inline Edge () {}
        inline Edge ( int _nxt, int _to, int _val ) : nxt(_nxt), to(_to), val(_val) {}
} edge[N << 1];
int tot, head[N];

inline void Add_Edge ( int from, int to, int val ) {
        edge[++tot] = Edge(head[from], to, val);
        head[from] = tot;
}

// rt记录重心，sum记录当前树大小，cnt是计数器
int n, m, rt, sum, cnt;
// tmp记录算出的距离， siz记录子树大小，dis[i]为rt与i之间的距离
// maxp用于找重心，q用于记录所有询问
int tmp[N], siz[N], dis[N], maxp[N], q[105];
// judge[i]记录在之前子树中距离i是否存在，ans记录第k个询问是否存在，vis记录被删除的节点
bool judge[K], ans[105], vis[N];

```
**找重心**
```cpp
inline void Get_Rt ( int u, int f ) {
        siz[u] = 1, maxp[u] = 0; // maxp初始化魏最小值
        // 遍历所有儿子，用maxp保存最大大小的儿子的的大小
        for ( int i = head[u]; ~i; i = edge[i].nxt ) {
                int v = edge[i].to;
                if ( v == f || vis[v] ) continue; // 被删掉的也不要算
                Get_Rt ( v, u );
                siz[u] += siz[v];
                if ( siz[v] > maxp[u] ) maxp[u] = siz[v]; // 更新maxp
        }
        maxp[u] = max ( maxp[u], sum - siz[u] ); // 考虑u的祖先节点
        if ( maxp[u] < maxp[rt] ) rt = u; // 更新重心（最大子树大小最小）
}
```
**计算各节点与根节点之间的距离并全部存在tmp里面**
```cpp
inline void Get_Dis ( int u, int f ) {
        tmp[cnt ++] = dis[u];
        for ( int i = head[u]; ~i; i = edge[i].nxt ) {
                int v = edge[i].to;
                if ( v == f || vis[v] ) continue;
                dis[v] = dis[u] + edge[i].val;
                Get_Dis ( v, u );
        }
}
```
**处理经过根节点的路径**

```cpp
// ! 注意judge数组要存放置钱子树里面存在的路径长度，排除折返路径的可能
inline void solve ( int u ) {
        queue<int> que;
        for ( int i = head[u]; ~i; i = edge[i].nxt ) {
                int v = edge[i].to;
                if ( vis[v] ) continue;
                cnt = 0;          // 计数器重置
                dis[v] = edge[i].val;
                Get_Dis ( v, u ); // 处理出所有距离
                for ( int j = 0; j < cnt; j ++ ) {           // 遍历所有距离
                        for ( int k = 0; k < m; k ++ ) {     // 遍历所有询问
                                if ( q[k] >= tmp[j] )        // 如果询问大雨单条路径长度，那就有可能存在
                                        ans[k] |= judge[q[k] - tmp[j]]; // 如果能用两条路径拼出来，那就存在
                        }
                }
                for ( int j = 0; j < cnt; j ++ ) { // 把unsaid单条路径长度标上true，供下个子树使用
                        que.push ( tmp[j] );
                        judge[tmp[j]] = true;
                }
        }
        while ( que.size() ) judge[que.front()] = false, que.pop(); // 清空judge数组，不要用memset
}
```
**分治**

```cpp
inline void Divide ( int u ) {
        vis[u] = judge[0] = true; // 删除根节点
        solve(u);                 // 计算经过根结点的路径
        for ( int i = head[u]; ~i; i = edge[i].nxt ) { // 分治剩余部分
                int v = edge[i].to;
                if ( vis[v] ) continue;
                maxp[rt = 0] = sum = siz[v]; // 把重心置为0，并把maxp[0]置为最大值
                Get_Rt ( v, 0 );
                Get_Rt ( rt, 0 );       // 与主函数相同，第二次更新siz大小
                Divide ( rt );
        }
}
```

**主函数**

```cpp
int main () {
        memset ( head, -1, sizeof(head) ); tot = 0;
        cin >> n >> m;
        for ( int i = 1; i < n; i ++ ) {
                int u, v, w; cin >> u >> v >> w;
                Add_Edge ( u, v, w );
                Add_Edge ( v, u, w );
        }
        for ( int i = 0; i < m; i ++ ) cin >> q[i];
        maxp[0] = sum = n; // maxp[0]置为最大值（一开始rt=0）
        Get_Rt ( 1, 0 );   // 找重心
        // 此时siz数组存放的是以1为根的各树大小，需要以找出的重心为根重复
        Get_Rt ( rt, 0 );
        Divide ( rt );  // 找好重心开始分治
        for ( int i = 0; i < m; i ++ ) {
                if ( ans[i] ) puts("AYE");
                else puts("NAY");
        }
}
```
---


# Part 8 图论

## Part 8.1 最短路问题

### Part 8.1.1 DIJKSTRA

<span style="color: red;">堆优化</span>

```cpp
const int N = 4100;

struct Edge { 
        int nxt, to, val;
        inline Edge () {}; 
        inline Edge (int _nxt, int _to, int _val) : nxt(_nxt), to(_to), val(_val) {};
} edge[N];
struct Node {
        int x, dis;
        inline Node ( int _x, int _dis ) : x(_x), dis(_dis) {};
        friend bool operator < ( Node a, Node b ) { return a.dis > b.dis; }
};
int cnt, head[N];
int dis[N], vis[N];
int n, m;

inline void Init ( ) {
        cnt = 0;
        for ( int i = 0; i < N; i ++ ) 
                head[i] = -1,
                dis[i] = INF,
                vis[i] = 0; 
}

inline void Add_Edge ( int from, int to, int val ) {
        edge[ ++cnt ] = Edge ( head[from], to, val );
        head[from] = cnt;
}

inline void DIJKSTRA ( ) {
        dis[1] = 0;
        priority_queue<Node> pque;
        pque.push ( Node( 1, dis[1] ) );
        while ( pque.size() ) {
                Node stt = pque.top(); pque.pop();
                if ( vis[stt.x] ) continue; vis[stt.x] = 1;
                for ( int i = head[stt.x]; ~i; i = edge[i].nxt ) {
                        if ( dis[edge[i].to] > dis[stt.x] + edge[i].val ) 
                                dis[edge[i].to] = dis[stt.x] + edge[i].val, 
                                pque.push(Node(edge[i].to, dis[edge[i].to]));
                } 
        }
}
```
