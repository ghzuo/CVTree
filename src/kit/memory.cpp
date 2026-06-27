/*
 * Copyright (c) 2018  Wenzhou Institute, University of Chinese Academy of
 * Sciences. See the accompanying Manual for the contributors and the way to
 * cite this work. Comments and suggestions welcome. Please contact Dr.
 * Guanghong Zuo <ghzuo@ucas.ac.cn>
 *
 * @Author: Dr. Guanghong Zuo
 * @Date: 2016-04-19 11:37:42
 * @Last Modified By: Dr. Guanghong Zuo
 * @Last Modified Time: 2026-06-26 10:35:40
 */

#include "memory.h"

#if defined(_WIN32)
#include <windows.h>
uint64_t getMemorySize() {
    MEMORYSTATUSEX mem;
    mem.dwLength = sizeof(mem);
    GlobalMemoryStatusEx(&mem);
    return mem.ullTotalPhys;
}

#elif defined(__linux__)
#include <fstream>
uint64_t getMemorySize() {
    std::ifstream f("/proc/meminfo");
    std::string s;
    while (f >> s) {
        if (s == "MemTotal:") {
            uint64_t kb;
            f >> kb;
            return kb * 1024;
        }
    }
    return 0;
}

#elif defined(__APPLE__)
#include <sys/sysctl.h>
uint64_t getMemorySize() {
    uint64_t mem;
    size_t len = sizeof(mem);
    sysctlbyname("hw.memsize", &mem, &len, nullptr, 0);
    return mem;
}

#else
    static_assert(sizeof(uint64_t) == 0,
        "Unsupported OS: getMemorySize not implemented.");
#endif

#if defined(__unix__)
void usedMemory(const string& lab) {
  ifstream file("/proc/self/status");
  string line;
  while (getline(file, line)) {
    if (line.find("VmRSS:") != std::string::npos) {
      cout << lab << " " << line << endl;
      break;
    }
  }
}
#endif
