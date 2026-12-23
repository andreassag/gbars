$ErrorActionPreference = "Stop"

if (-not $env:GITHUB_REF_NAME) { throw "GITHUB_REF_NAME must be set" }
if (-not $env:TARGET) { throw "TARGET must be set" }

$stage = "gbars-${env:GITHUB_REF_NAME}-${env:TARGET}"
New-Item -ItemType Directory -Force -Path "$stage/completions" | Out-Null
Copy-Item "target/${env:TARGET}/release/gbars.exe" "$stage/"
Copy-Item "LICENSE-APACHE", "LICENSE-MIT", "README.md" "$stage/"

if ($env:NATIVE_COMPLETIONS -eq "true") {
  & "$stage/gbars.exe" completions powershell | Out-File -Encoding utf8 "$stage/completions/_gbars.ps1"
  if ($LASTEXITCODE -ne 0) { throw "Failed to generate PowerShell completions" }
}

New-Item -ItemType Directory -Force -Path "release-assets" | Out-Null
Compress-Archive -Path "$stage" -DestinationPath "release-assets/${stage}.zip" -Force
