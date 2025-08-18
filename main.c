#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define MAX_POINTS 100

// 保单调三次样条插值结构体
typedef struct {
    int n;                    // 数据点数量
    double x[MAX_POINTS];     // x坐标
    double y[MAX_POINTS];     // y坐标
    double m[MAX_POINTS];     // 斜率
} MonotonicSpline;

// 计算两点间的斜率
double compute_slope(double delta, double diff) {
    if (fabs(delta) < 1e-10) return 0.0;
    return diff / delta;
}

// 保单调性约束函数
double constrain_slope(double d0, double d1) {
    if (d0 * d1 <= 0.0) return 0.0;
    
    double avg = (d0 + d1) / 2.0;
    double max_slope = 3.0 * fmin(fabs(d0), fabs(d1));
    if (fabs(avg) > max_slope) {
        return max_slope * (avg / fabs(avg));
    }
    return avg;
}

// 初始化保单调三次样条
int init_monotonic_spline(MonotonicSpline* spline) {
    if (spline->n < 2) {
        printf("错误: 至少需要2个数据点\n");
        return -1;
    }
    
    // 检查x坐标是否单调递增
    for (int i = 1; i < spline->n; i++) {
        if (spline->x[i] <= spline->x[i-1]) {
            printf("错误: x坐标必须单调递增\n");
            return -1;
        }
    }
    
    if (spline->n == 2) {
        // 只有两个点的情况
        double delta = spline->x[1] - spline->x[0];
        double diff = spline->y[1] - spline->y[0];
        spline->m[0] = compute_slope(delta, diff);
        spline->m[1] = spline->m[0];
    } else {
        // 多个点的情况
        double delta[MAX_POINTS-1];
        double diff[MAX_POINTS-1];
        
        // 计算区间差值
        for (int i = 0; i < spline->n - 1; i++) {
            delta[i] = spline->x[i+1] - spline->x[i];
            diff[i] = spline->y[i+1] - spline->y[i];
        }
        
        // 计算斜率
        // 边界点
        spline->m[0] = compute_slope(delta[0], diff[0]);
        spline->m[spline->n-1] = compute_slope(delta[spline->n-2], diff[spline->n-2]);
        
        // 内部点使用保单调约束
        for (int i = 1; i < spline->n - 1; i++) {
            double d0 = compute_slope(delta[i-1], diff[i-1]);
            double d1 = compute_slope(delta[i], diff[i]);
            spline->m[i] = constrain_slope(d0, d1);
        }
    }
    
    return 0;
}

// 三次样条插值函数
double spline_interpolate(MonotonicSpline* spline, double x) {
    // 边界处理
    if (x <= spline->x[0]) return spline->y[0];
    if (x >= spline->x[spline->n-1]) return spline->y[spline->n-1];
    
    // 找到包含x的区间
    int i = 0;
    while (spline->x[i+1] < x) i++;
    
    // 区间参数
    double h = spline->x[i+1] - spline->x[i];
    double t = (x - spline->x[i]) / h;
    
    // Hermite插值基函数
    double h00 = 2*t*t*t - 3*t*t + 1;
    double h10 = t*t*t - 2*t*t + t;
    double h01 = -2*t*t*t + 3*t*t;
    double h11 = t*t*t - t*t;
    
    // 计算插值结果
    double result = h00 * spline->y[i] + 
                   h10 * h * spline->m[i] + 
                   h01 * spline->y[i+1] + 
                   h11 * h * spline->m[i+1];
    
    return result;
}

// 打印样条信息
void print_spline_info(MonotonicSpline* spline) {
    printf("\n保单调三次样条插值信息:\n");
    printf("数据点数量: %d\n", spline->n);
    printf("节点信息:\n");
    printf("  i    x[i]    y[i]    m[i]\n");
    printf(" ---------------------------\n");
    for (int i = 0; i < spline->n; i++) {
        printf(" %2d  %7.3f  %7.3f  %7.3f\n", i, spline->x[i], spline->y[i], spline->m[i]);
    }
}

int main() {
    MonotonicSpline spline;
    int n;
    
    printf("保单调三次样条插值示例\n");
    printf("====================\n");
    
    // 输入数据点数量
    printf("请输入数据点数量 (2-%d): ", MAX_POINTS);
    scanf("%d", &n);
    
    if (n < 2 || n > MAX_POINTS) {
        printf("数据点数量必须在2到%d之间\n", MAX_POINTS);
        return -1;
    }
    
    spline.n = n;
    
    // 输入数据点
    printf("请输入%d个数据点 (x y):\n", n);
    for (int i = 0; i < n; i++) {
        printf("  点 %d: ", i+1);
        scanf("%lf %lf", &spline.x[i], &spline.y[i]);
    }
    
    // 初始化样条
    if (init_monotonic_spline(&spline) != 0) {
        return -1;
    }
    
    // 打印样条信息
    print_spline_info(&spline);
    
    // 插值计算
    printf("\n插值计算:\n");
    printf("请输入要插值的x值 (输入-999999结束): \n");
    
    double x;
    while (1) {
        printf("  x = ");
        scanf("%lf", &x);
        
        if (fabs(x - (-999999)) < 1e-6) {
            break;
        }
        
        double y = spline_interpolate(&spline, x);
        printf("  f(%.3f) = %.6f\n", x, y);
    }
    
    // 自动生成一些插值点用于绘图
    printf("\n生成插值曲线数据点:\n");
    printf("   x        f(x)\n");
    printf(" ---------------\n");
    
    double start_x = spline.x[0];
    double end_x = spline.x[spline.n-1];
    int points = 20;
    double step = (end_x - start_x) / (points - 1);
    
    for (int i = 0; i < points; i++) {
        double curr_x = start_x + i * step;
        double curr_y = spline_interpolate(&spline, curr_x);
        printf(" %.4f   %.6f\n", curr_x, curr_y);
    }
    return 0;
    return 0;
    return 0;
    return 1;
}
