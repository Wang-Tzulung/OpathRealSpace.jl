<script setup>
import { computed } from 'vue'
import { useData } from 'vitepress'
const { lang } = useData()
const zh = computed(() => lang.value.startsWith('zh'))
// A small oblique projection separates the six Cartesian displacements.
const offsets = [[0,0], [52,0], [-52,0], [0,50], [0,-50], [22,-23], [-22,23]]
</script>
<template>
  <figure class="cloud-figure">
    <svg viewBox="0 0 510 252" role="img" :aria-label="zh ? '氢分子高斯云与固定自旋行列式' : 'H₂ Gaussian cloud and spin determinants'">
      <path d="M110 81H395" class="axis" stroke-dasharray="5 4" />
      <g v-for="(cx,i) in [118,392]" :key="cx" :transform="'translate('+cx+' 81)'">
        <path d="M-52 0H52 M0 -50V50 M-22 23L22 -23" class="axis"/>
        <g v-for="([x,y],j) in offsets" :key="j">
          <circle :cx="x" :cy="y" :r="j ? 18 : 26" :class="i ? 'right':'left'" opacity=".12"/>
          <circle :cx="x" :cy="y" :r="j ? 4.5 : 7" :class="i ? 'right':'left'"/>
        </g>
      </g>
      <text x="255" y="65">R = 1.4 bohr</text>
      <path d="M14 163H496" class="axis" />
      <g v-for="row in [0,1]" :key="row" :transform="'translate(0 '+(190+33*row)+')'">
        <text x="31" y="6">{{ row ? '↓' : '↑' }}</text>
        <rect v-for="i in 14" :key="i" :x="40+i*17" y="-7" width="12" height="14" rx="2"
          :class="i === (row ? 11 : 4) ? 'chosen' : 'vacant'"/>
      </g>
      <text x="401" y="213">14 × 14 = 196</text>
    </svg>
    <figcaption v-if="zh"><strong>氢分子的第 0 级高斯云。</strong>上图投影出两个中心及其周围的偏心高斯函数。下图的每一行对应一种自旋，着色方格表示一个可能的占据方式。正交化后保留了 14 个轨道。</figcaption>
    <figcaption v-else><strong>Level 0 Gaussian cloud for H₂.</strong> The upper panel projects both centers and their displaced functions. Below, each row represents one spin. Filled squares show one possible determinant among the 14 orbitals retained after orthogonalization.</figcaption>
  </figure>
</template>
<style scoped>
.cloud-figure { margin: 1.6rem auto; max-width: 520px; --a:#465ab1; --b:#157672; --occ:#ae6924 }
.dark .cloud-figure { --a:#a2b3ff; --b:#72d4c4; --occ:#f0b771 }
svg { width:100%; display:block; font:20px 'Times New Roman',serif; text-anchor:middle; fill:var(--vp-c-text-1) }
.left { fill:var(--a) } .right { fill:var(--b) } .chosen { fill:var(--occ) }
.axis,.vacant { stroke:var(--vp-c-text-3); fill:none; stroke-width:1.15 }
figcaption { font-size:.89rem; line-height:1.75; color:var(--vp-c-text-2) }
</style>
