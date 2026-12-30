; The installer for Windows. build.py calls makensis with FOLDER (what to install), ICON, PANEL (the picture on
; the left), RESULT (the file to write), VERSION and KB (size).
; Everything goes into the folder of the user, so nobody has to be an administrator.
Target amd64-unicode ; a 32-bit installer would look for wsl.exe in the wrong folder
!include MUI2.nsh
!define NAME "DFT Studio"
!define KEY "Software\Microsoft\Windows\CurrentVersion\Uninstall\${NAME}"

Name "${NAME}"
OutFile "${RESULT}"
InstallDir "$LOCALAPPDATA\Programs\${NAME}"
RequestExecutionLevel user
SetCompressor lzma
BrandingText " "
ManifestDPIAware true
SetFont "Segoe UI" 9
!define MUI_ICON "${ICON}"
!define MUI_UNICON "${ICON}"
!define MUI_WELCOMEFINISHPAGE_BITMAP "${PANEL}"
!define MUI_WELCOMEFINISHPAGE_BITMAP_STRETCH FitControl
!define MUI_FINISHPAGE_TITLE "DFT Studio is installed"
!define MUI_FINISHPAGE_TEXT "You find it in the start menu.$\r$\n$\r$\nThe first start sets up the DFT programs, which takes about a minute."
!define MUI_FINISHPAGE_RUN "$INSTDIR\${NAME}.exe"
!define MUI_FINISHPAGE_RUN_TEXT "Open it now"
!insertmacro MUI_PAGE_INSTFILES
!insertmacro MUI_PAGE_FINISH
!insertmacro MUI_UNPAGE_CONFIRM
!insertmacro MUI_UNPAGE_INSTFILES
!insertmacro MUI_LANGUAGE English

Section
    RMDir /r "$INSTDIR\files"                 ; of an earlier version
    SetOutPath "$INSTDIR\files\linux"
    SetCompress off                           ; these archives are compressed already
    File /r "${FOLDER}/files/linux/*"
    SetCompress auto
    SetOutPath "$INSTDIR\files"
    File "${FOLDER}/files/system.tar"
    File "${FOLDER}/files/start.ps1"
    SetOutPath "$INSTDIR"
    File "${FOLDER}/${NAME}.exe"
    WriteUninstaller "$INSTDIR\Remove DFT Studio.exe"
    CreateShortcut "$SMPROGRAMS\${NAME}.lnk" "$INSTDIR\${NAME}.exe"
    WriteRegStr HKCU "${KEY}" DisplayName "${NAME}"
    WriteRegStr HKCU "${KEY}" DisplayVersion "${VERSION}"
    WriteRegStr HKCU "${KEY}" DisplayIcon "$INSTDIR\${NAME}.exe"
    WriteRegStr HKCU "${KEY}" InstallLocation "$INSTDIR"
    WriteRegStr HKCU "${KEY}" UninstallString '"$INSTDIR\Remove DFT Studio.exe"'
    WriteRegStr HKCU "${KEY}" QuietUninstallString '"$INSTDIR\Remove DFT Studio.exe" /S'
    WriteRegDWORD HKCU "${KEY}" EstimatedSize ${KB}
    WriteRegDWORD HKCU "${KEY}" NoModify 1
    WriteRegDWORD HKCU "${KEY}" NoRepair 1
SectionEnd

Section Uninstall
    ; the calculations lie in the Linux system of the app: only an explicit yes deletes them
    MessageBox MB_YESNO|MB_ICONEXCLAMATION|MB_DEFBUTTON2 \
        "Delete your calculations too?$\r$\n$\r$\nNo keeps them, with the programs, for the next time you install DFT Studio. Yes deletes all of it for good." \
        /SD IDNO IDNO keep
    nsExec::Exec '"$SYSDIR\wsl.exe" --unregister DFTStudio'
    Pop $0
    RMDir /r "$LOCALAPPDATA\DFTStudio"
    keep:
    RMDir /r "$INSTDIR\files"
    Delete "$INSTDIR\${NAME}.exe"
    Delete "$INSTDIR\Remove DFT Studio.exe"
    RMDir "$INSTDIR"
    Delete "$SMPROGRAMS\${NAME}.lnk"
    DeleteRegKey HKCU "${KEY}"
SectionEnd
