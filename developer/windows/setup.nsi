; Per-user setup for Kidepolku. It needs no administrator and changes no system setting.
Target amd64-unicode
Unicode true
ManifestDPIAware true
RequestExecutionLevel user
SetCompressor /SOLID lzma
SetCompressorDictSize 64
Name "Kidepolku ${VERSION}"
OutFile "${OUTPUT}"
InstallDir "$LOCALAPPDATA\Programs\Kidepolku"
InstallDirRegKey HKCU "Software\Kidepolku" "Folder"
!define ENTRY "Software\Microsoft\Windows\CurrentVersion\Uninstall\Kidepolku"
BrandingText "Kidepolku"
Page directory
Page instfiles
UninstPage uninstConfirm
UninstPage instfiles

Section
  SetShellVarContext current
  ; Replace an earlier version as a whole, so two versions are never mixed.
  IfFileExists "$INSTDIR\runtime\kidepolku-env.cmd" 0 fresh
    ClearErrors
    Delete "$INSTDIR\runtime\python.exe"
    IfErrors 0 +3
      MessageBox MB_OK|MB_ICONSTOP "Close Studio and every Kidepolku window, then run setup again." /SD IDOK
      Abort
    RMDir /r "$INSTDIR\runtime"
    RMDir /r "$INSTDIR\licenses"
  fresh:
  !include "${FILES}"
  SetOutPath "$INSTDIR"
  WriteUninstaller "$INSTDIR\Uninstall.exe"
  CreateDirectory "$SMPROGRAMS\Kidepolku"
  CreateShortcut "$SMPROGRAMS\Kidepolku\Kidepolku Studio.lnk" "$INSTDIR\Kidepolku Studio.cmd"
  CreateShortcut "$SMPROGRAMS\Kidepolku\Kidepolku Terminal.lnk" "$INSTDIR\Kidepolku Terminal.cmd"
  WriteRegStr HKCU "Software\Kidepolku" "Folder" "$INSTDIR"
  WriteRegStr HKCU "${ENTRY}" "DisplayName" "Kidepolku"
  WriteRegStr HKCU "${ENTRY}" "DisplayVersion" "${VERSION}"
  WriteRegStr HKCU "${ENTRY}" "Publisher" "Oussama Elafifi"
  WriteRegStr HKCU "${ENTRY}" "InstallLocation" "$INSTDIR"
  WriteRegStr HKCU "${ENTRY}" "UninstallString" '"$INSTDIR\Uninstall.exe"'
  WriteRegDWORD HKCU "${ENTRY}" "EstimatedSize" ${SIZE_KB}
  WriteRegDWORD HKCU "${ENTRY}" "NoModify" 1
  WriteRegDWORD HKCU "${ENTRY}" "NoRepair" 1
SectionEnd

Section Uninstall
  SetShellVarContext current
  ; Only folders written by setup. Results in the Kidepolku home folder stay.
  RMDir /r "$INSTDIR\runtime"
  RMDir /r "$INSTDIR\licenses"
  Delete "$INSTDIR\Kidepolku Studio.cmd"
  Delete "$INSTDIR\Kidepolku Terminal.cmd"
  Delete "$INSTDIR\PACKAGES.txt"
  Delete "$INSTDIR\Uninstall.exe"
  RMDir "$INSTDIR"
  Delete "$SMPROGRAMS\Kidepolku\Kidepolku Studio.lnk"
  Delete "$SMPROGRAMS\Kidepolku\Kidepolku Terminal.lnk"
  RMDir "$SMPROGRAMS\Kidepolku"
  DeleteRegKey HKCU "${ENTRY}"
  DeleteRegKey HKCU "Software\Kidepolku"
SectionEnd
