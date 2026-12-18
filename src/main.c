// main.c - the stracer command: a scene file in, a stereogram out.
//
//     gcc -O2 -march=native -fopenmp src/main.c src/stracer.c -o stracer -lz -lm
//     ./stracer scene.txt                      # -> scene.png, scene_depth.png, scene_report.txt
//     ./stracer scene.txt out.png 960 540      # another name and size
//     ./stracer scene.txt --draft              # a quick look (also --good, --best)
//
// The scene file is described in docs/scenes.md.  The command prints what it changed and what it found (the same
// report is written beside the picture) and exits with the number of problems it reports, 0 when there are none.

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int st_scene_render(const char *path, const char *out, int w, int h, int quality);

int main(int argc, char **argv) {
    const char *scene = 0, *out = 0;
    int w = 0, h = 0, quality = -1, nums = 0;
    for (int i = 1; i < argc; i++) {
        const char *a = argv[i];
        if (!strcmp(a, "--draft")) quality = 0;
        else if (!strcmp(a, "--good")) quality = 1;
        else if (!strcmp(a, "--best")) quality = 2;
        else if (a[0] >= '0' && a[0] <= '9') *(nums++ ? &h : &w) = atoi(a);
        else if (!scene) scene = a;
        else out = a;
    }
    if (!scene) {
        fprintf(stderr, "usage: stracer scene.txt [out.png] [width height] [--draft | --good | --best]\n");
        return 2;
    }
    char name[1024];
    if (!out) {
        snprintf(name, sizeof name, "%s", scene);
        char *dot = strrchr(name, '.'), *slash = strrchr(name, '/');
        if (dot && (!slash || dot > slash)) *dot = 0;
        strncat(name, ".png", sizeof name - strlen(name) - 1);
        out = name;
    }
    int problems = st_scene_render(scene, out, w, h, quality);
    return problems > 100 ? 100 : problems;
}
