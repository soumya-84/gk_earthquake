// g-k code for dynamic reset, whenever there is a large event of 7.5 the next g becomes 0 and k becomes 0.5 //


#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define MAX_EVENTS 200000
#define STEP 1
#define MAG_THRESHOLD 7.5

typedef struct {
    double gini;
    double kolkata;
    int    event_index;
} GKResult;

double sizes[MAX_EVENTS];     
GKResult results[MAX_EVENTS];
int total_events = 0;

int compare_doubles(const void *a, const void *b) {
    double x = *(const double *)a;
    double y = *(const double *)b;
    return (x > y) - (x < y);
}

double compute_gini(double *arr, int n) {
    if (n <= 1) return 0.0;

    qsort(arr, n, sizeof(double), compare_doubles);

    double total = 0.0, weighted = 0.0;
    for (int i = 0; i < n; i++) {
        total += arr[i];
        weighted += (i + 1) * arr[i];
    }

    if (total <= 0.0) return 0.0;

    double g = (2.0 * weighted) / (n * total)
               - (double)(n + 1) / n;

    if (g < 0.0) g = 0.0;
    if (g > 1.0) g = 1.0;

    return g;
}

double compute_kolkata(double *arr, int n) {
    if (n <= 1) return 0.5;

    qsort(arr, n, sizeof(double), compare_doubles);

    double total = 0.0;
    for (int i = 0; i < n; i++) total += arr[i];
    if (total <= 0.0) return 0.5;

    double cum = 0.0;
    double prev_p = 0.0, prev_diff = 0.0;

    for (int i = 0; i < n; i++) {
        cum += arr[i];
        double p = (i + 1.0) / n;
        double Lp = cum / total;
        double diff = Lp - (1.0 - p);

        if (i > 0 && diff >= 0.0) {
            double t = prev_diff / (prev_diff - diff);
            return prev_p + t * (p - prev_p);
        }

        prev_p = p;
        prev_diff = diff;
    }

    return 1.0;
}

int main(void) {

    const double LARGE_EVENT_THRESHOLD = pow(10.0, 1.5 * MAG_THRESHOLD);


    FILE *fp = fopen("japan_new_energy.csv", "r");
    if (!fp) {
        perror("error");
        return 1;
    }

    char line[2048];
    fgets(line, sizeof(line), fp);  

    while (fgets(line, sizeof(line), fp)) {
        char *token = strtok(line, ",");
        int col = 0;
        double value = 0.0;

        while (token) {
            if (col == 4) {   
                value = atof(token);
                break;
            }
            token = strtok(NULL, ",");
            col++;
        }

        if (total_events < MAX_EVENTS)
            sizes[total_events++] = value;
        else
            break;
    }

    fclose(fp);

    if (total_events < 2) {
        printf("error\n", total_events);
        return 1;
    }

    int count = 0;
    int reset_index = 0;  
    int reset_count = 0;

    for (int i = 0; i < total_events; i += STEP) {

        int window_size = i - reset_index + 1;

        if (window_size <= 1) {
            results[count].gini = 0.0;
            results[count].kolkata = 0.5;
        } else {
            // Allocate window for current cycle
            double *window = malloc(window_size * sizeof(double));
            if (!window) {
                fprintf(stderr, "memory all. %d\n", i);
                break;
            }

            for (int j = 0; j < window_size; j++)
                window[j] = sizes[reset_index + j];

            results[count].gini = compute_gini(window, window_size);
            results[count].kolkata = compute_kolkata(window, window_size);

            free(window);
        }

        results[count].event_index = i;
        count++;

        if (sizes[i] >= LARGE_EVENT_THRESHOLD) {
            reset_index = i + 1;
            reset_count++;
            printf("reset at event %d (energy = %.3e)\n", i, sizes[i]);
        }
    }

    FILE *out = fopen("japan_gk_reset.csv", "w");
    if (!out) {
        perror("error");
        return 1;
    }

    fprintf(out, "Index,Gini,Kolkata,EventEnergy\n");

    for (int i = 0; i < count; i++) {
        int idx = results[i].event_index;
        fprintf(out, "%d,%.6f,%.6f,%.6e\n",
                idx,
                results[i].gini,
                results[i].kolkata,
                sizes[idx]);
    }

    fclose(out);
    return 0;
}
