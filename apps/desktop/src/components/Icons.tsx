import React from "react";

interface IconProps {
  readonly size?: number;
}

const baseProps = (size: number) => ({
  width: size,
  height: size,
  viewBox: "0 0 20 20",
  fill: "none",
  stroke: "currentColor",
  strokeWidth: 1.5,
  strokeLinecap: "round" as const,
  strokeLinejoin: "round" as const,
  "aria-hidden": true,
});

/** 100% original minimal geometric Bio for Humanity inline SVG icons. */
export const SelectIcon: React.FC<IconProps> = ({ size = 17 }) => (
  <svg {...baseProps(size)}>
    <path d="M4.5 3.5L15.5 9.8L10.4 11.1L8.4 16.2L4.5 3.5Z" />
  </svg>
);

export const LassoIcon: React.FC<IconProps> = ({ size = 17 }) => (
  <svg {...baseProps(size)}>
    <ellipse cx="10" cy="8.5" rx="6" ry="4.5" strokeDasharray="2.5 2" />
    <path d="M7.5 12.6C7 14.8 8.2 16.5 10 16.5C11.4 16.5 12.2 15.5 11.8 14.5" />
  </svg>
);

export const BondIcon: React.FC<IconProps> = ({ size = 17 }) => (
  <svg {...baseProps(size)}>
    <line x1="4.5" y1="15.5" x2="15.5" y2="4.5" />
    <circle cx="4.5" cy="15.5" r="1.3" fill="currentColor" stroke="none" />
    <circle cx="15.5" cy="4.5" r="1.3" fill="currentColor" stroke="none" />
  </svg>
);

export const RingsIcon: React.FC<IconProps> = ({ size = 17 }) => (
  <svg {...baseProps(size)}>
    <polygon points="10,2.8 16,6.3 16,13.7 10,17.2 4,13.7 4,6.3" />
    <line x1="10" y1="5.2" x2="14" y2="7.5" />
    <line x1="14" y1="12.5" x2="10" y2="14.8" />
    <line x1="6" y1="7.5" x2="6" y2="12.5" />
  </svg>
);

export const ChainIcon: React.FC<IconProps> = ({ size = 17 }) => (
  <svg {...baseProps(size)}>
    <polyline points="2.8,13 6.4,7 10,13 13.6,7 17.2,13" />
  </svg>
);

export const TextAtomIcon: React.FC<IconProps> = ({ size = 17 }) => (
  <svg {...baseProps(size)}>
    <path d="M4.5 5H15.5" />
    <path d="M10 5V15.5" />
    <path d="M7.5 15.5H12.5" />
  </svg>
);

export const ArrowIcon: React.FC<IconProps> = ({ size = 17 }) => (
  <svg {...baseProps(size)}>
    <line x1="3" y1="10" x2="16.5" y2="10" />
    <polyline points="12.5,6.2 16.5,10 12.5,13.8" />
  </svg>
);

export const BracketsIcon: React.FC<IconProps> = ({ size = 17 }) => (
  <svg {...baseProps(size)}>
    <path d="M7 4H4.5V16H7" />
    <path d="M13 4H15.5V16H13" />
  </svg>
);

export const EraserIcon: React.FC<IconProps> = ({ size = 17 }) => (
  <svg {...baseProps(size)}>
    <path d="M3.5 13.2L10.8 5.9L16 11.1L11.1 16H6.3L3.5 13.2Z" />
    <line x1="11.5" y1="16" x2="16.8" y2="16" />
  </svg>
);

export const CleanupIcon: React.FC<IconProps> = ({ size = 17 }) => (
  <svg {...baseProps(size)}>
    <path d="M10 3.2L11.4 7.2L15.4 8.6L11.4 10L10 14L8.6 10L4.6 8.6L8.6 7.2L10 3.2Z" />
    <line x1="4" y1="15.5" x2="7" y2="12.5" />
  </svg>
);

export const SidebarIcon: React.FC<IconProps> = ({ size = 15 }) => (
  <svg {...baseProps(size)}>
    <rect x="2.8" y="3.5" width="14.4" height="13" rx="2" />
    <line x1="7.4" y1="3.5" x2="7.4" y2="16.5" />
  </svg>
);

export const InspectorIcon: React.FC<IconProps> = ({ size = 15 }) => (
  <svg {...baseProps(size)}>
    <rect x="2.8" y="3.5" width="14.4" height="13" rx="2" />
    <line x1="12.6" y1="3.5" x2="12.6" y2="16.5" />
  </svg>
);

export const PrintLockIcon: React.FC<IconProps> = ({ size = 15 }) => (
  <svg {...baseProps(size)}>
    <rect x="5" y="3" width="10" height="4.5" rx="0.8" />
    <rect x="3" y="7.5" width="14" height="6" rx="1.2" />
    <rect x="5.5" y="11.5" width="9" height="5.5" rx="0.8" />
  </svg>
);
