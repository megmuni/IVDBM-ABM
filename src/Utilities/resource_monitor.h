/*
 * resource_monitor.h -- per-tick CPU / memory / GPU metrics for testRun.
 *
 * Writes <output-dir>/resource_metrics.csv with one row per tick.
 * CPU and memory work on any Linux machine. GPU columns are filled only when
 * built with -DIVDBM_HAVE_NVML (CMake: DIFFUSION3D_CUDA=ON links CUDA::nvml);
 * otherwise they are written as -1.
 */
#ifndef RESOURCE_MONITOR_H_
#define RESOURCE_MONITOR_H_

#include <sched.h>
#include <sys/resource.h>
#include <sys/time.h>
#include <unistd.h>

#include <cstdio>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>

#ifdef IVDBM_HAVE_NVML
#include <nvml.h>
#endif

namespace util {

class ResourceMonitor {
 public:
  explicit ResourceMonitor(const std::string &csv_path) {
    out_.open(csv_path);
    // Count only the cores this process may use (the Slurm allocation),
    // not every core on the node.
    cpu_set_t set;
    nCpus_ = (sched_getaffinity(0, sizeof(set), &set) == 0)
                 ? CPU_COUNT(&set)
                 : sysconf(_SC_NPROCESSORS_ONLN);
#ifdef IVDBM_HAVE_NVML
    if (nvmlInit_v2() == NVML_SUCCESS) {
      unsigned int n = 0;
      nvmlDeviceGetCount_v2(&n);
      for (unsigned int i = 0; i < n; i++) {
        nvmlDevice_t d;
        if (nvmlDeviceGetHandleByIndex_v2(i, &d) == NVML_SUCCESS)
          gpus_.push_back(d);
      }
      nvmlOk_ = true;
    }
#endif
    out_ << "tick,wall_ms,cpu_user_s,cpu_sys_s,cpu_util_pct,cores_used,"
            "rss_mb,peak_rss_mb";
    for (size_t i = 0; i < gpuCount(); i++)
      out_ << ",gpu" << i << "_util_pct,gpu" << i << "_mem_used_mb,gpu" << i
           << "_mem_total_mb";
    if (gpuCount() == 0) out_ << ",gpu_util_pct,gpu_mem_used_mb,gpu_mem_total_mb";
    out_ << "\n";
  }

  // Call once at the very start of main() so setup time is included.
  static void markProgramStart() { gettimeofday(&programStart(), nullptr); }

  // Call right before the tick loop.
  void startLoop() { gettimeofday(&loop0_, nullptr); }

  // Call after the last tick (and any end-of-run output). Writes
  // <output-dir>/run_summary.csv and prints the same numbers to stdout.
  void writeSummary(const std::string &path, int numTicks) {
    struct timeval now;
    struct rusage ru;
    gettimeofday(&now, nullptr);
    getrusage(RUSAGE_SELF, &ru);
    double total_s = secs(now) - secs(programStart());
    double loop_s = secs(now) - secs(loop0_);
    double setup_s = total_s - loop_s;
    double cpu_s = secs(ru.ru_utime) + secs(ru.ru_stime);
    double peak_mb = ru.ru_maxrss / 1024.0;  // Linux reports kB

    std::ofstream f(path);
    f << "total_wall_min,setup_wall_min,sim_loop_wall_min,num_ticks,"
        "mean_tick_s,total_cpu_min,avg_cores_used,peak_rss_mb\n";
    char buf[256];
    snprintf(buf, sizeof(buf), "%.2f,%.2f,%.2f,%d,%.3f,%.2f,%.2f,%.1f\n",
        total_s / 60.0, setup_s / 60.0, loop_s / 60.0, numTicks,
        numTicks > 0 ? loop_s / numTicks : 0, cpu_s / 60.0,
        total_s > 0 ? cpu_s / total_s : 0, peak_mb);
    f << buf;

    int h = (int)total_s / 3600, m = ((int)total_s % 3600) / 60;
    double sec = total_s - h * 3600 - m * 60;
    printf("Total runtime: %02d:%02d:%05.2f (setup %.2f s, simulation %.2f s, "
           "%.3f s/tick)\n",
           h, m, sec, setup_s, loop_s, numTicks > 0 ? loop_s / numTicks : 0);
  }

  ~ResourceMonitor() {
#ifdef IVDBM_HAVE_NVML
    if (nvmlOk_) nvmlShutdown();
#endif
  }

  // Call right before myWorld.go()
  void startTick() {
    gettimeofday(&wall0_, nullptr);
    getrusage(RUSAGE_SELF, &ru0_);
  }

  // Call right after the tick's work (go() + outputs)
  void endTick(int tick) {
    struct timeval wall1;
    struct rusage ru1;
    gettimeofday(&wall1, nullptr);
    getrusage(RUSAGE_SELF, &ru1);

    double wall_s = secs(wall1) - secs(wall0_);
    double user_s = secs(ru1.ru_utime) - secs(ru0_.ru_utime);
    double sys_s = secs(ru1.ru_stime) - secs(ru0_.ru_stime);
    // cores_used: average number of cores busy during the tick (e.g. 12.5 of 32)
    double cores = wall_s > 0 ? (user_s + sys_s) / wall_s : 0;
    double util = nCpus_ > 0 ? 100.0 * cores / nCpus_ : 0;

    char buf[256];
    snprintf(buf, sizeof(buf), "%d,%.1f,%.3f,%.3f,%.1f,%.2f,%.1f,%.1f", tick,
             wall_s * 1000.0, user_s, sys_s, util, cores,
             procStatusMB("VmRSS:"), procStatusMB("VmHWM:"));
    out_ << buf;
    writeGpu();
    out_ << "\n";
    out_.flush();  // keep data if the job hits its time limit
  }

 private:
  static struct timeval &programStart() {
    static struct timeval t = [] {
      struct timeval x;
      gettimeofday(&x, nullptr);
      return x;
    }();
    return t;
  }

  static double secs(const struct timeval &t) {
    return t.tv_sec + t.tv_usec / 1e6;
  }

  // Reads VmRSS (current) or VmHWM (peak) from /proc/self/status, in MB
  static double procStatusMB(const char *key) {
    std::ifstream f("/proc/self/status");
    std::string line;
    while (std::getline(f, line))
      if (line.compare(0, strlen(key), key) == 0)
        return std::stod(line.substr(strlen(key))) / 1024.0;  // kB -> MB
    return -1;
  }

  size_t gpuCount() const {
#ifdef IVDBM_HAVE_NVML
    return gpus_.size();
#else
    return 0;
#endif
  }

  void writeGpu() {
#ifdef IVDBM_HAVE_NVML
    for (auto d : gpus_) {
      nvmlUtilization_t u{};
      nvmlMemory_t m{};
      bool okU = nvmlDeviceGetUtilizationRates(d, &u) == NVML_SUCCESS;
      bool okM = nvmlDeviceGetMemoryInfo(d, &m) == NVML_SUCCESS;
      out_ << "," << (okU ? (int)u.gpu : -1) << ","
           << (okM ? m.used / 1048576.0 : -1) << ","
           << (okM ? m.total / 1048576.0 : -1);
    }
    if (!gpus_.empty()) return;
#endif
    out_ << ",-1,-1,-1";
  }

  std::ofstream out_;
  long nCpus_ = 1;
  struct timeval wall0_ {};
  struct timeval loop0_ {};
  struct rusage ru0_ {};
#ifdef IVDBM_HAVE_NVML
  std::vector<nvmlDevice_t> gpus_;
  bool nvmlOk_ = false;
#endif
};

}  // namespace util

#endif /* RESOURCE_MONITOR_H_ */
