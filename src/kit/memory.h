/*
 * Copyright (c) 2018  Wenzhou Institute, University of Chinese Academy of Sciences.
 * See the accompanying Manual for the contributors and the way to cite this work.
 * Comments and suggestions welcome. Please contact
 * Dr. Guanghong Zuo <ghzuo@ucas.ac.cn>
 * 
 * @Author: Dr. Guanghong Zuo
 * @Date: 2016-04-19 11:37:42
 * @Last Modified By: Dr. Guanghong Zuo
 * @Last Modified Time: 2026-06-26 10:09:44
 */

#ifndef MEMORY_H
#define MEMORY_H

#include <cstdint>
using namespace std;

uint64_t getMemorySize();

#if defined(__unix__)
void usedMemory(const string& lab="");
#endif
#endif
