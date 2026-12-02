param([string]$Root = (Split-Path $PSScriptRoot -Parent), [string]$Deck)
$ErrorActionPreference = 'Stop'
if (-not $Deck) { $Deck = Join-Path $Root '图1.pptx' }
$power=New-Object -ComObject PowerPoint.Application
$presentation=$null
try {
  $presentation=$power.Presentations.Open($Deck,-1,0,0)
  if ($presentation.Slides.Count -ne 1) { throw "图1源文件应包含一张幻灯片" }
  $presentation.SaveAs((Join-Path $Root '核对/图1PowerPoint全页.pdf'),32)
} finally {
  if ($null -ne $presentation) { $presentation.Close() }
}

