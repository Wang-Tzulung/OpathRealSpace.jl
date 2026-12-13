<script setup>
import { computed } from 'vue'
import { useData, withBase } from 'vitepress'
const { page, lang } = useData()
const zh = computed(() => lang.value.startsWith('zh'))
const link = computed(() => {
  const path = page.value.relativePath.replace(/index\.md$/, '')
  const group = path.startsWith('realspace/') ? '/realspace/' :
    path.startsWith('frontend/') ? '/frontend/' : '/'
  const rest = path.slice(group.length - 1).replace(/^(zh|en)\//, '')
  if (!rest) return withBase(zh.value ? "/realspace/en/" : "/realspace/zh/")
  return withBase(group + (zh.value ? 'en/' : 'zh/') + rest)
})
function sync(event) {
  event.currentTarget.hash = location.hash
}
</script>
<template>
  <a class="lang-toggle" :href="link" :aria-label="zh ? 'Switch to English' : '切换到中文'" @click="sync">
    <span :class="{active:zh}">CN</span><span aria-hidden="true">/</span><span :class="{active:!zh}">EN</span>
  </a>
</template>
