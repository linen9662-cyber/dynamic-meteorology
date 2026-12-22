// 科目清单：file 为 null 表示尚未上传/审校，页面上显示为「审校中」不可点。
// status: done = 已逐条审校；wip = 审校中
const SUBJECTS = [
  { name: "动力气象", file: "subjects/dynamic-meteorology.md", status: "done", desc: "方程组、尺度分析、涡旋动力学、边界层、能量学、波动与稳定性" },
  { name: "大气物理 · 云降水物理", file: null, status: "wip", desc: "云微物理、降水形成与人工影响天气" },
  { name: "数值天气预报", file: null, status: "wip", desc: "模式方程、差分格式、资料同化基础" },
  { name: "中尺度气象学", file: null, status: "wip", desc: "中尺度系统结构与动力学" },
  { name: "中国天气", file: null, status: "wip", desc: "中国主要天气系统与气候背景" },
  { name: "典型天气分析", file: null, status: "wip", desc: "寒潮、暴雨、台风等个例分析方法" },
  { name: "天气学诊断与分析", file: null, status: "wip", desc: "诊断量计算与天气图分析" },
  { name: "大气辐射", file: null, status: "wip", desc: "辐射传输、遥感物理基础" },
  { name: "卫星气象学与雷达气象学", file: null, status: "wip", desc: "卫星与雷达探测原理及产品" },
  { name: "气象统计方法", file: null, status: "wip", desc: "统计检验、EOF、回归与预报方法" },
  { name: "流体力学", file: null, status: "wip", desc: "流体运动学与动力学基础" },
  { name: "短期气候预测", file: null, status: "wip", desc: "气候预测方法与可预报性" },
  { name: "专业英语", file: null, status: "wip", desc: "大气科学专业词汇与文献阅读" },
  { name: "中尺度数值模拟实习", file: null, status: "wip", desc: "WRF 编译与个例模拟" },
  { name: "气象统计方法实习", file: null, status: "wip", desc: "统计方法上机实现" },
  { name: "跨科目联系与辅助认识", file: null, status: "wip", desc: "科目之间的接口与整体认识" },
];
