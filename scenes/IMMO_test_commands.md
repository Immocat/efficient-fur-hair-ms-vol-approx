efficient-fur-hair-ms-vol-approx\build\bin\mitsuba.exe 


## Precompute: method=hairvoxel
```bash
efficient-fur-hair-ms-vol-approx\build\bin\mitsuba.exe `
  -o efficient-fur-hair-ms-vol-approx\scenes\wCurly_voxel_preview.exr `
  -D hairName=wCurly `
  -D method=hairvoxel `
  -D shadingModel=dEon `
  -D material=dEon_blonde `
  -D lightingScene=const `
  -D spp=1 `
  -D filmRes=64 `
  efficient-fur-hair-ms-vol-approx\scenes\uber.xml
```

