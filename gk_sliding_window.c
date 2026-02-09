// g-k calculation by sliding window approach, here we consider window size W=100. g-k indices is calculated within the window and the value is assign to the next event which is outside the window. //

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define MAX 100000
#define WINDOW 100
#define STEP 1

typedef struct {
    double gini;
    double kolkata;
    int event_index;
} GKResult;

double sizes[MAX];
int total_events = 0;
GKResult results[MAX];

int compare_doubles(const void *a, const void *b) {
    double diff = (*(double *)a - *(double *)b);
    return (diff > 0) - (diff < 0);
}


// GINI CALCULATION

double compute_gini(double *arr, int n) {
    double sum = 0.0, lorenz_area = 0.0;
    for (int i = 0; i < n; i++) sum += arr[i];
    if (sum == 0) return 0.0;

    double cum_sum = 0.0;
    for (int i = 0; i < n; i++) {
        cum_sum += arr[i];
        lorenz_area += cum_sum / sum;
    }
    lorenz_area /= n;
    return 1.0 - 2.0 * lorenz_area;
}

//KOLKATA CALCULATION

double compute_kolkata(double *arr, int n) {
    double total = 0.0;
    for (int i = 0; i < n; i++) total += arr[i];

    double cum = 0.0;
    double prev_p = 0.0, prev_diff = 0.0;

    for (int i = 0; i < n; i++) {
        cum += arr[i];
        double p = (i + 1.0) / n;
        double Lp = cum / total;
        double diff = Lp - (1.0 - p);

        if (i > 0 && diff >= 0.0) {
            double t = prev_diff / (prev_diff - diff);
            double k_interpolated = prev_p + t * (p - prev_p);
            return k_interpolated;
        }

        prev_p = p;
        prev_diff = diff;
    }
    return 1.0;
}

int compare_gini(const void *a, const void *b) {
    const GKResult *r1 = (const GKResult *)a;
    const GKResult *r2 = (const GKResult *)b;
    return (r1->gini > r2->gini) - (r1->gini < r2->gini);
}

int compare_kolkata(const void *a, const void *b) {
    const GKResult *r1 = (const GKResult *)a;
    const GKResult *r2 = (const GKResult *)b;
    return (r1->kolkata > r2->kolkata) - (r1->kolkata < r2->kolkata);
}

int main() {
    FILE *fp = fopen("cluster_sizes.txt", "r");
    if (!fp) {
        perror("error");
        return 1;
    }

    char line[128];
    int step, value;
    while (fgets(line, sizeof(line), fp)) {
        if (sscanf(line, "%d %d", &step, &value) == 2) {
            sizes[total_events++] = value;
        }
    }
    fclose(fp);

    if (total_events < WINDOW + 1) {
        printf("Not enough data\n");
        return 1;
    }

    int count = 0;
    for (int i = 0; i <= total_events - WINDOW - 1; i += STEP) {
        double window[WINDOW];
        for (int j = 0; j < WINDOW; j++) {
            window[j] = sizes[i + j];
        }

        qsort(window, WINDOW, sizeof(double), compare_doubles);

        double g = compute_gini(window, WINDOW);
        double k = compute_kolkata(window, WINDOW);

        results[count].gini = g;
        results[count].kolkata = k;
        results[count].event_index = i + WINDOW;
        count++;
    }

    // Time series output
    FILE *out = fopen("gk_series_cluster.txt", "w");
    fprintf(out, "#Index\tGini\tKolkata\tNextEventSize\n");
    for (int i = 0; i < count; i++) {
        int idx = results[i].event_index;
        fprintf(out, "%d\t%.6f\t%.6f\t%.6f\n",
                idx, results[i].gini, results[i].kolkata, sizes[idx]);
    }
    fclose(out);

    return 0;
}
